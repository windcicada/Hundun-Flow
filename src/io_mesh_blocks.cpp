// SPDX-License-Identifier: Apache-2.0
#include "io_mesh_blocks_detail.hpp"
#include "io_block_files_detail.hpp"
#include "io_coast_detail.hpp"
#include "io_coast_grid_detail.hpp"

#include <algorithm>
#include <exception>
#include <fstream>
#include <sstream>
#include <string>

namespace hundun::detail::metric {
namespace {

template<class F> void together(MPI_Comm comm,F action) {
  std::exception_ptr error;
  try { action(); } catch (...) { error=std::current_exception(); }
  int ok=!error;
  MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,comm);
  if (error) std::rethrow_exception(error);
  if (!ok) throw std::runtime_error("block setup failed on another rank");
}

// The receiver's ijk ordering is already decoded by read_coast_decomp.
// Translate native cells 2..n+1 into the single-overlap block numbering.
Shape position(const std::array<int,6>& range,int ordinal) {
  Shape a{};
  for (int d=0;d<3;++d) {
    const int length=range[2*d+1]-range[2*d];
    const int count=1+std::abs(length);
    a[d]=range[2*d]-1+(length<0 ? -1 : 1)*(ordinal%count);
    ordinal/=count;
  }
  if (ordinal) throw std::runtime_error("inconsistent partition transfer extent");
  return a;
}

void append(Interface& join,const Block& b,const CoastTransfer& row,Shape other) {
  const auto& t=row.receive;
  const int count=(1+std::abs(t[0]-t[1]))*(1+std::abs(t[2]-t[3]))*(1+std::abs(t[4]-t[5]));
  for (int j=0;j<count;++j) {
    const Shape x=position(row.send,j),y=position(t,j);
    int side=-1;
    for (int d=0;d<3;++d) {
      if (x[d]<1 || x[d]>other[d] || y[d]<0 || y[d]>b.n[d]+1)
        throw std::runtime_error("unsupported nonlocal face source");
      if (!y[d] || y[d]==b.n[d]+1) {
        if (side!=-1) throw std::runtime_error("corner in partition face map");
        side=2*d+int(y[d]>0);
      }
    }
    if (side<0) throw std::runtime_error("partition face inside block");
    const int q=b.index(y[0],y[1],y[2]);
    const int p=x[0]+(other[0]+2)*(x[1]+(other[1]+2)*x[2]);
    join.links.push_back({q-b.step(side),side,row.source,p});
  }
}

void panels(const CoastGrid& source,Block& b) {
  for (int side=0;side<6;++side) {
    const auto& face=source.faces[side^1];
    const int d=side/2,r=(d+1)%3,s=(d+2)%3;
    const int base=(side%2 ? b.n[d]+1 : 0)*b.stride[d];
    for (int k=1;k<=b.n[s];++k)
      for (int j=1;j<=b.n[r];++j) {
        const int q=base+j*b.stride[r]+k*b.stride[s];
        b.tag[q]=face.marker[j+k*face.columns];
        b.site[q]=Site::exterior;
      }
  }
}

std::vector<unsigned char> read_mask(const std::filesystem::path& path,Shape n) {
  std::vector<unsigned char> data(std::size_t(n[0])*n[1]*n[2]);
  std::ifstream in(path,std::ios::binary);
  if (!in.read(reinterpret_cast<char*>(data.data()),std::streamsize(data.size())) ||
      in.peek()!=std::char_traits<char>::eof() || in.bad() ||
      std::any_of(data.begin(),data.end(),[](unsigned char x) { return x>1; }))
    throw std::runtime_error("expected one 0/1 byte per owned cell in "+path.string());
  return data;
}

// Read on the wet side only, after remote wet flags are known. An
// internal boundary must not disconnect a pair of communicating cells.
void read_internal(Block& b,const std::filesystem::path& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("missing internal face list "+path.string());
  std::string line;
  int number=0;
  while (std::getline(in,line)) {
    ++number;
    std::istringstream data(line);
    int i,j,k,side,marker;
    std::string extra;
    if (!(data>>i>>j>>k>>side>>marker) || (data>>extra) ||
        i<0 || i>=b.n[0] || j<0 || j>=b.n[1] || k<0 || k>=b.n[2] ||
        side<0 || side>5 || marker==0 || marker==-100)
      throw std::runtime_error("invalid internal face "+path.string()+":"+std::to_string(number));
    const int p=b.index(i+1,j+1,k+1),q=p+b.step(side);
    if (!b.wet[p] || b.wet[q] || b.site[q]==Site::exterior)
      throw std::runtime_error("expected wet to dry internal face "+path.string()+":"+std::to_string(number));
    b.internal.push_back({p,side,marker});
  }
  if (in.bad()) throw std::runtime_error("cannot read "+path.string());
  auto& v=b.internal;
  std::sort(v.begin(),v.end(),[](FaceMarker a,FaceMarker c) {
    return a.cell==c.cell ? a.side<c.side : a.cell<c.cell;
  });
  for (std::size_t n=1;n<v.size();++n)
    if (v[n-1].cell==v[n].cell && v[n-1].side==v[n].side)
      throw std::runtime_error("repeated internal face in "+path.string());
}

void convert(Mesh& m,const CoastGrid& source,const int* flags,const std::vector<unsigned char>& mask) {
  auto& b=m.grid;
  for (int k=0;k<=b.n[2];++k)
    for (int j=0;j<=b.n[1];++j)
      for (int i=0;i<=b.n[0];++i) {
        const int v=source.offset(i+1,j+1,k+1);
        b.node[b.index(i,j,k)]={source.vertex[0][v],source.vertex[1][v],source.vertex[2][v]};
      }
  b.each([&](int p,int i,int j,int k) {
    const int old=source.offset(i+1,j+1,k+1);
    b.wet[p]=mask.empty() ? (!flags || flags[old]!=0) : mask[i-1+b.n[0]*(j-1+b.n[1]*(k-1))];
    if (!b.wet[p]) return;
    Cell c;
    if (!b.cell(p,c) || c.closure>256*std::numeric_limits<double>::epsilon())
      throw std::runtime_error("invalid hexahedron at grid_vv cell "+std::to_string(i+1)+","+
                               std::to_string(j+1)+","+std::to_string(k+1));
    b.centre[p]=c.centre;
    b.volume[p]=c.volume;
    m.jacobian[p]=source.jacobian[old];
    m.max_closure=std::max(m.max_closure,c.closure);
  });
  panels(source,b);
}

}  // namespace

Mesh read_blocks(MPI_Comm comm,const std::filesystem::path& decomp,
                 const std::filesystem::path& surface,const std::filesystem::path& masks,
                 const std::filesystem::path& internal) {
  CoastBlock native(comm);
  int ranks{};
  MPI_Comm_size(comm,&ranks);
  CoastDecomp layout;
  CoastGrid source;
  together(comm,[&] {
    if (!surface.empty() && !masks.empty()) throw std::runtime_error("conflicting fluid masks");
    layout=read_coast_decomp(decomp);
    if (int(layout.owned.size())!=ranks)
      throw std::runtime_error("mesh needs one MPI rank per domain");
    source=read_coast_grid(decomp,layout,native.rank);
    if (!surface.empty() && !std::filesystem::is_regular_file(surface))
      throw std::runtime_error("binary STL not found");
  });
  Mesh mesh(source.owned);
  together(comm,[&] {
    if (!surface.empty()) classify_coast_grid(native,layout,source,surface);
    std::vector<unsigned char> mask;
    if (!masks.empty()) mask=read_mask(block_mask(masks,native.rank),source.owned);
    convert(mesh,source,surface.empty() ? nullptr : native.i("imbflag"),mask);
    for (const auto& r:layout.transfers)
      if (r.depth==1 && r.kind==1 && r.target==native.rank)
        append(mesh.join,mesh.grid,r,layout.owned.at(r.source));
  });
  mesh.join.connect(comm,mesh.grid);
  together(comm,[&] {
    for (std::size_t q=0;q<mesh.grid.site.size();++q)
      if ((mesh.grid.site[q]==Site::partition)!=(mesh.grid.tag[q]==-100))
        throw std::runtime_error("partition map and grid face marker disagree");
    if (!internal.empty()) read_internal(mesh.grid,block_faces(internal,native.rank));
  });
  return mesh;
}

}  // namespace hundun::detail::metric
