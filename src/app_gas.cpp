// SPDX-License-Identifier: Apache-2.0
// Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12

#include "chem_gas_detail.hpp"
#if defined(HUNDUN_REACTING_CANTERA)
#include "cantera.hpp"
#include <dlfcn.h>
#endif
#include "app_identity_detail.hpp"
#include "io_case_json_detail.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <spawn.h>
#include <stdexcept>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;

namespace hundun::detail {
namespace {
using Vector=std::vector<double>;
using Node=yyjson_val*;
using Path=std::filesystem::path;

Path helper() {
  if (const auto* base=std::getenv("HUNDUN_GAS_TOOLS")) return Path(base)/"gas_case.py";
  const Path dir=std::filesystem::canonical("/proc/self/exe").parent_path();
  for (auto p:{dir/"../share/hundun/gas",dir/"../tools",dir/"gas"}) {
    if (std::filesystem::is_regular_file(p/"gas_case.py"))
      return std::filesystem::canonical(p/"gas_case.py");
  }
  throw std::runtime_error("install gas tools or specify HUNDUN_GAS_TOOLS");
}

// Only the coordinator starts the generator. No shell or case-provided command.
std::string prepare(int argc,char** argv) {
  std::string tool=helper().string();
  std::string python=std::getenv("HUNDUN_GAS_PYTHON") ? std::getenv("HUNDUN_GAS_PYTHON") : "python3";
  std::string flags="-B";
  std::vector<char*> cmd{python.data(),flags.data(),tool.data()};
  for (int i=2;i<argc;++i) cmd.push_back(argv[i]);
  cmd.push_back(nullptr);
  int pipe_fd[2]{};
  if (pipe(pipe_fd)) throw std::runtime_error("cannot capture gas metadata");
  posix_spawn_file_actions_t actions;
  pid_t pid{};
  int error=posix_spawn_file_actions_init(&actions);
  if (!error) {
    error=posix_spawn_file_actions_addclose(&actions,pipe_fd[0]) ||
          posix_spawn_file_actions_adddup2(&actions,pipe_fd[1],STDOUT_FILENO) ||
          posix_spawn_file_actions_addclose(&actions,pipe_fd[1]) ||
          posix_spawnp(&pid,python.c_str(),&actions,nullptr,cmd.data(),environ);
    posix_spawn_file_actions_destroy(&actions);
  }
  close(pipe_fd[1]);
  std::string wire;
  constexpr std::size_t limit=64u*1024*1024;
  std::array<char,8192> buf{};
  while (!error) {
    const auto n=read(pipe_fd[0],buf.data(),buf.size());
    if (n<0 && errno==EINTR) continue;
    if (n<=0) {error=n<0;break;}
    if (wire.size()<=limit) wire.append(buf.data(),static_cast<std::size_t>(n));
  }
  close(pipe_fd[0]);
  if (!pid) throw std::runtime_error("cannot start gas generator, check HUNDUN_GAS_PYTHON");
  int status{};
  while (waitpid(pid,&status,0)<0) {
    if (errno==EINTR) continue;
    throw std::runtime_error("cannot wait for gas generator");
  }
  if (error || !WIFEXITED(status) || WEXITSTATUS(status)!=0 || wire.empty() || wire.size()>limit)
    throw std::runtime_error("gas preparation failed before integration");
  return wire;
}

bool broadcast_metadata(MPI_Comm comm,std::string& wire) {
  int count=static_cast<int>(wire.size());
  if (MPI_Bcast(&count,1,MPI_INT,0,comm)!=MPI_SUCCESS || !count) return false;
  int failed=0;
  try { wire.resize(count); } catch (...) { failed=1; }
  if (MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS || failed)
    return false;
  return MPI_Bcast(wire.data(),count,MPI_CHAR,0,comm)==MPI_SUCCESS;
}

Node field(Node obj,const char* key) {
  auto* p=yyjson_obj_get(obj,key);
  if (!p) throw std::runtime_error(std::string("missing field ")+key);
  return p;
}

double number(Node p) {
  if (!yyjson_is_num(p) || !std::isfinite(yyjson_get_num(p)))
    throw std::runtime_error("invalid gas data");
  return yyjson_get_num(p);
}

std::string text(Node p) {
  if (!yyjson_is_str(p) || yyjson_get_len(p)==0)
    throw std::runtime_error("invalid gas label");
  return yyjson_get_str(p);
}

Vector values(Node data,const char* key) {
  Vector out;
  std::size_t i,n;
  Node v;
  yyjson_arr_foreach(field(data,key),i,n,v) out.push_back(number(v));
  return out;
}

void compare(const Vector& x,const Vector& ref,const char* role) {
  if (x.size()!=ref.size()) throw std::runtime_error("incomplete gas reference");
  double peak=0.;
  for (double value:ref) peak=std::max(peak,std::abs(value));
  for (std::size_t j=0;j<x.size();++j) {
    if (!std::isfinite(x[j]) || std::abs(x[j]-ref[j])>1.e-9*std::max(std::abs(ref[j]),peak*1.e-6)+1.e-24)
      throw std::runtime_error(std::string("mapped Cantera mismatch: ")+role+"["+std::to_string(j)+"]");
  }
}

double dot(const Vector& a,const Vector& b) {
  return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}

struct Trial {
  GasKernel gas;
  GasState state;
  GasWork work{};
  double enthalpy{},energy_error{},element_error{},mass_error{},load_s{},advance_s{};
  int step{};

  void initialize(Node root) {
    const double start=MPI_Wtime();
    gas.weights=values(root,"weights");
    gas.gas_constant=number(field(root,"gas_constant"));
    gas.t_min=number(field(root,"min"));
    gas.t_max=number(field(root,"max"));
    std::size_t i,n;
    Node v;
    yyjson_arr_foreach(field(root,"names"),i,n,v) gas.names.push_back(text(v));
    for (double j:values(root,"order")) {
      if (!(j>=0 && j<gas.names.size() && std::floor(j)==j))
        throw std::runtime_error("invalid gas permutation");
      gas.to_phase.push_back(static_cast<std::size_t>(j));
    }
    gas.load(text(field(root,"path")),text(field(root,"sha256")),text(field(root,"key")));
    state={number(field(root,"temperature")),number(field(root,"pressure")),values(root,"y")};
    Vector rates,cp,h;
    gas.evaluate(state.t,state.p,state.y,rates,cp,h);
    compare(rates,values(root,"wdot"),"wdot");
    compare(cp,values(root,"cp"),"cp");
    compare(h,values(root,"h"),"h");
    load_s=MPI_Wtime()-start;
  }

  void run(Node root) {
    std::size_t i,n;
    Node v;
    Vector rates,cp,h;
    gas.evaluate(state.t,state.p,state.y,rates,cp,h);
    const auto dt=number(field(root,"dt"));
    const int steps=yyjson_get_bool(field(root,"prepare")) ? 0 : int(number(field(root,"steps")));
    const auto initial=state.y;
    const auto h0=dot(h,initial);
    const double begin=MPI_Wtime();
    step=int(number(field(root,"step")));
    for (int k=0;k<steps;++k) {
      const auto w=advance_gas(gas,state,dt);
      work.steps+=w.steps; work.calls+=w.calls; work.jacobians+=w.jacobians;
      work.retries+=w.retries;
      ++step;
    }
    advance_s=MPI_Wtime()-begin;
    gas.evaluate(state.t,state.p,state.y,rates,cp,h);
    enthalpy=dot(h,state.y);
    energy_error=std::abs(enthalpy-h0);
    mass_error=std::abs(std::accumulate(state.y.begin(),state.y.end(),0.)-1.);
    yyjson_arr_foreach(field(root,"elements"),i,n,v) {
      double diff=0.;
      for (std::size_t j=0;j<gas.names.size();++j) {
        if (auto* fraction=yyjson_obj_get(v,gas.names[j].c_str()))
          diff+=number(fraction)*(state.y[j]-initial[j]);
      }
      element_error=std::max(element_error,std::abs(diff));
    }
    if (!std::isfinite(enthalpy) || mass_error>2e-12 || element_error>1e-10 ||
        energy_error>1e-7*std::max(1.e5,std::abs(h0)))
      throw std::runtime_error("gas mass, element or adiabatic enthalpy closure");
  }
};

void report(Node root,const Trial& a,int ranks,double startup) {
  std::unique_ptr<yyjson_mut_doc,decltype(&yyjson_mut_doc_free)> doc(
      yyjson_mut_doc_new(nullptr),yyjson_mut_doc_free);
  auto* d=doc.get();
  auto* out=yyjson_mut_obj(d);
  yyjson_mut_doc_set_root(d,out);
  for (auto key:{"key","identity","mechanism","phase","cache","build_s","cache_s","reference",
                "order","names","n_reactions","fuel","oxidizer","phi","dt","prepare"})
    yyjson_mut_obj_add_val(d,out,key,yyjson_val_mut_copy(d,field(root,key)));
  yyjson_mut_obj_add_str(d,out,"backend","generated");
  yyjson_mut_obj_add_int(d,out,"ranks",ranks);
  yyjson_mut_obj_add_int(d,out,"step",a.step);
  // Bind the exact floating-point payload to this inlet, phase and species layout.
  std::string payload=text(field(root,"identity"));
  payload.append(reinterpret_cast<const char*>(&a.step),sizeof(a.step));
  for (double x:{a.state.t,a.state.p}) payload.append(reinterpret_cast<const char*>(&x),sizeof(x));
  payload.append(reinterpret_cast<const char*>(a.state.y.data()),a.state.y.size()*sizeof(double));
  RuntimeSha256Digest checksum{};
  if (!runtime_sha256_bytes({reinterpret_cast<const std::uint8_t*>(payload.data()),payload.size()},checksum))
    throw std::runtime_error("cannot identify reactor state");
  yyjson_mut_obj_add_str(d,out,"state_sha256",checksum.data());
  yyjson_mut_obj_add_real(d,out,"t",a.state.t);
  yyjson_mut_obj_add_real(d,out,"p",a.state.p);
  yyjson_mut_obj_add_real(d,out,"h_J_kg",a.enthalpy);
  yyjson_mut_obj_add_real(d,out,"dh_J_kg",a.energy_error);
  yyjson_mut_obj_add_real(d,out,"element_error",a.element_error);
  yyjson_mut_obj_add_real(d,out,"mass_error",a.mass_error);
  yyjson_mut_obj_add_real(d,out,"prepare_s",startup);
  yyjson_mut_obj_add_real(d,out,"load_s",a.load_s);
  yyjson_mut_obj_add_real(d,out,"advance_s",a.advance_s);
  yyjson_mut_obj_add_int(d,out,"dvode_steps",a.work.steps);
  yyjson_mut_obj_add_int(d,out,"rhs",a.work.calls);
  yyjson_mut_obj_add_int(d,out,"retries",a.work.retries);
  yyjson_mut_obj_add_int(d,out,"jacobians",a.work.jacobians);
  auto* y=yyjson_mut_obj_add_obj(d,out,"y");
  for (std::size_t j=0;j<a.state.y.size();++j)
    yyjson_mut_obj_add_real(d,y,a.gas.names[j].c_str(),a.state.y[j]);
  std::unique_ptr<char,decltype(&std::free)> json(yyjson_mut_write(d,0,nullptr),std::free);
  if (!json) throw std::runtime_error("cannot encode gas result");
  std::cout<<json.get()<<'\n';
}
} // namespace

#if defined(HUNDUN_REACTING_CANTERA)
std::shared_ptr<const chemistry::MaterialRates> load_rates(
    MPI_Comm comm,const Path& directory,const Path& mechanism,
    const std::string& phase,const std::string& sha,
    const std::string& backend,const std::string& thermal) {
  int rank{};
  if (MPI_Comm_rank(comm,&rank)!=MPI_SUCCESS) return {};
  std::string wire;
  if (!rank) try {
    std::string path=std::filesystem::canonical(directory/mechanism).string();
    std::string option="--rates",name=phase,digest=sha;
    const bool accelerated=backend=="kinetix" || thermal=="kinetix";
    if (accelerated && !std::getenv("HUNDUN_KINETIX"))
      throw std::runtime_error("HUNDUN_KINETIX is unset");
    std::string probe="--probe",material="--material",reaction=backend,props=thermal;
    char* args[]={nullptr,nullptr,path.data(),option.data(),name.data(),digest.data(),
                  probe.data(),material.data(),reaction.data(),props.data()};
    wire=prepare(accelerated ? 10 : 7,args);
  } catch (const std::exception& e) {wire=std::string("!")+e.what();}
  if (!broadcast_metadata(comm,wire)) throw std::runtime_error("material metadata broadcast failed");
  if (wire.front()=='!') throw std::runtime_error(wire.substr(1));
  std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)> doc(
      yyjson_read(wire.data(),wire.size(),0),yyjson_doc_free);
  if (!doc) throw std::runtime_error("invalid rate metadata");
  auto* root=yyjson_doc_get_root(doc.get());
  if (auto* error=yyjson_obj_get(root,"error")) throw std::runtime_error(text(error));
  auto rates=std::make_shared<chemistry::MaterialRates>();
  rates->key=text(field(root,"key"));
  rates->binary_sha256=text(field(root,"sha256"));
  rates->phase=text(field(root,"phase"));
  rates->mechanism_sha256=text(field(root,"mechanism_sha256"));
  rates->reactions=yyjson_get_uint(field(root,"n_reactions"));
  GasKernel gas;
  gas.weights=values(root,"weights");
  std::size_t i,n;
  Node v;
  yyjson_arr_foreach(field(root,"names"),i,n,v) gas.names.push_back(text(v));
  gas.to_phase.resize(gas.names.size());
  std::iota(gas.to_phase.begin(),gas.to_phase.end(),0U);
  gas.load(text(field(root,"path")),rates->binary_sha256,rates->key,false);
  rates->species=std::move(gas.names);
  rates->molecular_weights=std::move(gas.weights);
  rates->library=std::move(gas.library);
  using Api=chemistry::MaterialRates;
  const auto symbol=[&](const char* name) {
    auto* fn=dlsym(rates->library.get(),name);
    if (!fn) throw std::runtime_error(std::string("missing material kernel ")+name);
    return fn;
  };
  if (backend=="generated") {
    rates->prepare=reinterpret_cast<Api::Prepare>(symbol("hf_material"));
    rates->evaluate=reinterpret_cast<Api::Evaluate>(symbol("hf_material_source"));
  } else if (backend=="kinetix") {
    rates->kinetics=reinterpret_cast<Api::Kinetics>(symbol("hf_kx_rates"));
  } else if (backend!="direct") throw std::runtime_error("unknown material kinetics");
  if (thermal=="kinetix")
    rates->thermal=reinterpret_cast<Api::Thermal>(symbol("hf_kx_thermo"));
  if (rates->phase!=phase ||
      rates->mechanism_sha256!=sha || !rates->reactions)
    throw std::runtime_error("incompatible material rate library");
  if (!rank) std::fprintf(stdout,
      "GAS_RATES backend=%s integrator=cvode constraint=fixed_T_rho thermo=%s "
      "phase=%s species=%zu reactions=%zu key=%s sha256=%s cache=%s build_s=%.6g cache_s=%.6g\n",
      backend.c_str(),thermal.c_str(),phase.c_str(),rates->species.size(),rates->reactions,rates->key.c_str(),
      rates->binary_sha256.c_str(),text(field(root,"cache")).c_str(),
      number(field(root,"build_s")),number(field(root,"cache_s")));
  return rates;
}
#endif

int run_gas(MPI_Comm comm,int argc,char** argv) {
  int rank{},ranks{};
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&ranks);
  std::string wire;
  const double start=MPI_Wtime();
  if (!rank) try {wire=prepare(argc,argv);}
  catch (const std::exception& e) {std::cerr<<"gas: "<<e.what()<<'\n';}
  if (!broadcast_metadata(comm,wire)) return 1;
  const double startup=MPI_Wtime()-start;
  std::unique_ptr<yyjson_doc,decltype(&yyjson_doc_free)> doc(
      yyjson_read(wire.data(),wire.size(),0),yyjson_doc_free);
  Trial trial;
  int failed=0;
  try {
    if (!doc) throw std::runtime_error("invalid gas metadata");
    trial.initialize(yyjson_doc_get_root(doc.get()));
  } catch (const std::exception& e) {
    failed=1;
    std::cerr<<"gas rank "<<rank<<": "<<e.what()<<'\n';
  }
  MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,comm);
  if (failed) return 1;
  try {
    trial.run(yyjson_doc_get_root(doc.get()));
  } catch (const std::exception& e) {
    failed=1;
    std::cerr<<"gas rank "<<rank<<": "<<e.what()<<'\n';
  }
  MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,comm);
  if (failed) return 1;
  auto expected=trial.state.y;
  expected.push_back(trial.state.t);
  auto local=expected;
  MPI_Bcast(expected.data(),static_cast<int>(expected.size()),MPI_DOUBLE,0,comm);
  failed=(local!=expected);
  MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,comm);
  if (failed) {
    if (!rank) std::cerr<<"gas: inconsistent results across workers\n";
    return 1;
  }
  if (!rank) try {report(yyjson_doc_get_root(doc.get()),trial,ranks,startup);}
  catch (const std::exception& e) {failed=1;std::cerr<<"gas: "<<e.what()<<'\n';}
  MPI_Bcast(&failed,1,MPI_INT,0,comm);
  return failed;
}
} // namespace hundun::detail
