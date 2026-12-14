#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""PDF import separates signed mechanical pressure from fixed thermodynamic p0."""
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys

binary,application,fixture,mpi,work=map(Path,sys.argv[1:])
if work.exists():shutil.rmtree(work)
shutil.copytree(fixture,work)
model=json.loads((work/'case.json').read_text())
model['reaction']['model']='esf_tpdf'
model['reaction']['ensemble']=dict(fields=2,seed=1234,initial_species_offsets=[0.]*12,tcr=dict(mode='off'))
model['reaction']['mixing']=dict(c_z=.25,turbulent_schmidt=.7)
p0=790216.58
model['flow']['thermodynamic_pressure_pa']=p0
(work/'case.json').write_text(json.dumps(model))
thermal=(work/'thermophysics.d').read_text()
species=re.findall(r'^species (\S+)$',thermal,re.M)
assert 'N2' in species and len(species)==7
fractions=[.232 if name=='O2' else .768 if name=='N2' else 0. for name in species]
h=gas=0.
temperature=300.
for name,y in zip(species,fractions):
    block=thermal.split('species '+name+'\n')[1].split('end_species')[0]
    mw=float(re.search(r'molecular_weight (\S+)',block).group(1))
    a=list(map(float,re.search(r'nasa7_low (.*)',block).group(1).split()))
    gas+=8314.46261815324*y/mw
    h+=8314.46261815324*y/mw*(sum(a[j]*temperature**(j+1)/(j+1) for j in range(5))+a[5])

def pack(path,values):
    path.write_bytes(struct.pack('<'+'d'*len(values),*values))

def transfer(name,pressure,eos_pressure,fields=2):
    root=work/name;root.mkdir()
    (root/'state.txt').write_text('HUNDUN_PDF_TRANSFER 1\n8 8 8 17 .001 1e-5 100000 %d 7\n'%fields+' '.join(species)+'\n')
    pack(root/'flow.f64',[value for i in range(512) for value in (0.,0.,0.,pressure(i))])
    pack(root/'rho_ref.f64',[eos_pressure(i)/(gas*temperature) for i in range(512)])
    (root/'fluid.u8').write_bytes(bytes([1])*512)
    for f in range(fields):pack(root/('pdf%d.f64'%f),(fractions+[h])*512)
    return root

def hashes(root):
    return {str(path.relative_to(root)):hashlib.sha256(path.read_bytes()).hexdigest()
            for path in root.rglob('*') if path.is_file()}

def run(source,label,ranks,success=True,native=False,failure='reconstruct status=1/24106',version=1,initialize=False,rebuild=False):
    output=work.with_name(work.name+'-'+label)
    if output.exists():shutil.rmtree(output)
    before=hashes(source)
    command=([application,'import',source,'--output',output,'--format','pdf-transfer-v%d'%version,'--case',work]
             if native else [binary,work,source,output])
    if rebuild:command+=['--rebuild-patch-flux']
    if initialize:command+=['--model-history','initialize']
    with (work/(label+'.log')).open('w') as log:
        result=subprocess.run(list(map(str,[mpi,'--oversubscribe','--bind-to','none','-n',ranks]+command)),stdout=log,stderr=log)
    text=(work/(label+'.log')).read_text()
    if native:assert hashes(source)==before,'native import changed source transfer'
    assert (result.returncode==0)==success,(label,text)
    if not success:
        assert failure in text,text
        assert not (output/'current').exists()
        return
    assert 'physical_readback=exact' in text and 'native_restart status=0/0' in text,text
    return output,json.loads((output/'import.json' if native else source/'native.json').read_text())

def pressure_records(root,expected,passive_values=()):
    generation=root/(root/'current').read_text().strip()
    owned=set()
    for path in generation.iterdir():
        data=path.read_bytes()
        if data[:8]!=b'H4RANK01':continue
        offset=0
        def take(fmt):
            nonlocal offset
            result=struct.unpack_from('<'+fmt,data,offset);offset+=struct.calcsize('<'+fmt)
            return result
        magic,version,ranks,rank=take('8sIII');assert version in (1,6)
        common=take('iiiQQQdddQQI');assert common[:3]==(8,8,8)
        reference=common[8];fields=[take('BHB') for _ in range(common[-1])]
        if version==6:record_identity,record_width=take('QI')
        box=take('iiiiii');begin=box[:3];shape=box[3:];count=math.prod(shape)
        scalar=0;passive=0
        for role,identity,width in fields:
            size,=take('Q');assert size==width*count
            values=take('d'*size)
            if role==4:
                name=model['transported_scalars'][scalar]['stable_name'];scalar+=1
                assert width==1 and all(v==fractions[species.index(name)] for v in values)
            if role==5:
                assert width==1 and all(v==passive_values[passive] for v in values)
                passive+=1
            if role!=1:continue
            for i,value in enumerate(values):
                xyz=(begin[0]+i%shape[0],begin[1]+i//shape[0]%shape[1],begin[2]+i//(shape[0]*shape[1]))
                assert xyz not in owned;owned.add(xyz)
                index=xyz[0]+8*(xyz[1]+8*xyz[2])
                assert value+reference==expected(index),(xyz,value,reference,expected(index))
        assert scalar==6
        assert passive==len(passive_values)
        if version==6:
            for axis in range(3):
                size,=take('Q');take('d'*size)
            size,=take('Q');assert size==record_width*count
            for cell in range(count):
                if model['reaction']['ensemble']['tcr']['model']=='cdphyso_dynamic_v1':
                    step,phase,ns=struct.unpack_from('<QQQ',data,offset+cell*record_width)
                    assert (step,phase,ns)==(17,1,7)
                    state=struct.unpack_from('<38d',data,offset+cell*record_width+24)
                    assert state==tuple([0.,0.,1.,1.,0.]*7+[8.,8.,8.]),state
                    continue
                step,calls,ns,clock,cphi=struct.unpack_from('<QQQQd',data,offset+cell*record_width)
                assert (step,calls,ns,clock,cphi)==(17,0,7,0,8.)
                for species_index in range(7):
                    row=struct.unpack_from('<ddddQ',data,offset+cell*record_width+40+species_index*40)
                    assert row==(0.,0.,.2,.2,0),row
    assert len(owned)==512

signed=lambda i: -17942736.+1000*(i%8)
positive=lambda i: 100000.+1000*(i%8)
negative=transfer('negative',signed,lambda i:p0)
plus=transfer('positive',positive,lambda i:p0)
two,audit=run(negative,'two',2)
four,again=run(negative,'four',4,native=True)
pos,other=run(plus,'positive',2)
for root,expected in ((two,signed),(four,signed),(pos,positive)):pressure_records(root,expected)
for report in (audit,again,other):
    assert report['pressure_model']=='fixed_thermodynamic'
    assert report['thermodynamic_pressure_pa']==p0
    assert report['mechanical_pressure_reference_pa']==100000.
    assert report['species_order']==species
    assert report['independent_species_order']==[s['stable_name'] for s in model['transported_scalars']]
    assert report['history']=='current_state_v1_rebuild'
    assert abs(report['native_mass_kg']-p0/(gas*temperature))<1e-11
    assert abs(report['native_energy_J']-(p0/(gas*temperature)*h-p0))<1e-8
    assert abs(report['relative_mass_change'])<1e-12
    assert abs(report['relative_energy_change'])<1e-12
for key in ('native_mass_kg','native_energy_J','reference_mass_kg','reference_energy_J'):
    assert audit[key]==other[key],(key,audit[key],other[key])
# A boundary-matched uniform field checks the first native recovery step.
equilibrium=transfer('equilibrium',lambda i:100000.,lambda i:p0)
seed,equilibrium_audit=run(equilibrium,'seed',2,native=True)
resumed=work.with_name(work.name+'-resumed')
if resumed.exists():shutil.rmtree(resumed)
with (work/'resume.log').open('w') as log:
    result=subprocess.run(list(map(str,[mpi,'--oversubscribe','--bind-to','none','-n',4,
        application,'run',work,'--output',resumed,'--steps',1,'--restart',seed,
        '--output-interval',0,'--restart-interval',1,'--diagnostics-interval',1])),stdout=log,stderr=log)
assert result.returncode==0,(work/'resume.log').read_text()[-12000:]
generation=resumed/'Restart'/(resumed/'Restart/current').read_text().strip()
manifest=(generation/'manifest.bin').read_bytes()
header=struct.unpack_from('<8sIIiiiQQQdddQQI',manifest)
assert header[12]==18 and abs(header[9]-.00101)<1e-16
# A current-state transfer has zero inlet-cell speed. Strict mode must reject
# it, even when the case has patch labels. Recovery is explicitly requested.
saved_case=(work/'case.json').read_bytes()
patch_case=json.loads(saved_case)
inlet=patch_case['boundaries']['x_min']
inlet.update(flow_kind='mass_flow_inlet',thermal_kind='none',temperature=temperature,
             pressure=100000.,direction=[1.,0.,0.],mass_flow_rate=0.003)
for item in inlet['scalars']:
    item.update(kind='dirichlet',value=.232 if item['stable_name']=='O2' else 0.)
labels=[0]*512
for z in range(8):
    for y in range(7):  # last strip closed
        labels[8*y+64*z]=1 if y<4 else 2
(work/'labels.d').write_bytes(struct.pack('<512i',*labels))
patch_case['patch_inlets']=dict(labels_file='labels.d',patches=[
    dict(label=i,face='x_min',immersed=False,boundary=dict(inlet,mass_flow_rate=rate))
    for i,rate in [(1,.001),(2,.002)]])
(work/'case.json').write_text(json.dumps(patch_case))
run(equilibrium,'patch-strict',2,False,failure='inlet_flux status=1/24117')
for n in (1,4):
    key='patch-rebuild-'+str(n)
    _,info=run(equilibrium,key,n,rebuild=True)
    assert info['patch_flux_history']=='prescribed_external_reconstruction'
    assert info['native_mass_kg']==equilibrium_audit['native_mass_kg'] or math.isclose(
        info['native_mass_kg'],equilibrium_audit['native_mass_kg'],rel_tol=1.e-12)
    log=(work/(key+'.log')).read_text()
    assert 'external_patches=2' in log and 'inlet_flux status=0/0' in log
(work/'case.json').write_bytes(saved_case)
run(equilibrium,'no-patches',2,False,failure='patch_recovery status=1/24118',rebuild=True)
# CLI admission preserves an existing checkpoint and both input directories.
for label,destination,extra in (
    ('existing',seed,[]),
    ('source',negative,[]),
    ('inside',negative/'out',[]),
    ('case',work,[]),
    ('duplicate',work.with_name(work.name+'-bad'),['--format','pdf-transfer-v1']),
    ('unknown',work.with_name(work.name+'-bad'),['--unexpected','value'])):
    original=hashes(seed)
    source_before=hashes(negative)
    command=[mpi,'--oversubscribe','--bind-to','none','-n',2,application,'import',negative,
             '--format','pdf-transfer-v1','--case',work,'--output',destination]+extra
    result=subprocess.run(list(map(str,command)),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    assert result.returncode!=0,(label,result.stdout)
    assert ('paths status=1/24112' if not extra else 'usage:') in result.stdout,result.stdout
    assert hashes(seed)==original and hashes(negative)==source_before,label
# Coupled EOS continues to require a positive absolute pressure.
model['flow'].pop('thermodynamic_pressure_pa');(work/'case.json').write_text(json.dumps(model))
run(negative,'rejected',2,False,native=True)
coupled=transfer('coupled',positive,positive)
root,coupled_audit=run(coupled,'coupled',1,native=True)
pressure_records(root,positive)
assert coupled_audit['pressure_model']=='coupled_eos'
assert coupled_audit['thermodynamic_pressure_pa'] is None
assert abs(coupled_audit['relative_mass_change'])<1e-12
# A single thermochemical field belongs to mean chemistry, not the paired
# stochastic ensemble. Exercise the public bridge and native BE recovery.
single=transfer('single',lambda i:100000.,lambda i:100000.,fields=1)
run(single,'single-esf',2,False,native=True,failure='case status=1/24110')
saved_reaction=model['reaction']
for mode in ('finite_rate_mean','auto'):
    reaction=dict(saved_reaction,model=mode)
    reaction.pop('ensemble')
    if mode=='auto':reaction['ensemble']={'fields':1}
    else:reaction.pop('mixing')
    model['reaction']=reaction
    (work/'case.json').write_text(json.dumps(model))
    single_seed,single_audit=run(single,'single-'+mode,2,native=True)
    pressure_records(single_seed,lambda i:100000.)
    assert abs(single_audit['relative_mass_change'])<1e-12
    single_run=work.with_name(work.name+'-single-resume-'+mode)
    if single_run.exists():shutil.rmtree(single_run)
    result=subprocess.run(list(map(str,[mpi,'--oversubscribe','--bind-to','none','-n',4,
        application,'run',work,'--output',single_run,'--steps',1,'--restart',single_seed,
        '--output-interval',0,'--restart-interval',1])),stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,universal_newlines=True)
    assert result.returncode==0,result.stdout[-12000:]
    single_generation=single_run/'Restart'/(single_run/'Restart/current').read_text().strip()
    single_header=struct.unpack_from('<8sIIiiiQQQdddQQI',(single_generation/'manifest.bin').read_bytes())
    assert single_header[12]==18 and abs(single_header[9]-.00101)<1e-16
model['reaction']=saved_reaction
(work/'case.json').write_text(json.dumps(model))
solid=transfer('solid',positive,positive)
(solid/'fluid.u8').write_bytes(bytes(512))
run(solid,'empty',2,False,native=True,failure='inventory status=1/24113')
# dyn711 requires the separately transported mixture fraction. V2 carries
# named source scalars; their order may differ from the native catalog.
model['flow']['thermodynamic_pressure_pa']=p0
model['reaction']['ensemble']['tcr']=dict(model='dyn711_v1',mode='experimental',
    fuel='C12H23',weak_rate_threshold=1e-30,mixture_fraction='Z',oxidizer_oxygen_mass_fraction=.232)
for name,value in (('Z',0.),('tracer',-.125)):
    model['transported_scalars'].append(dict(stable_name=name,role='passive_scalar',
        molecular_schmidt=.7,turbulent_schmidt=.7))
    for side in ('x_min','x_max'):
        model['boundaries'][side]['scalars'].append(dict(stable_name=name,kind='zero_gradient',
            value=0,backflow_kind='dirichlet',backflow_value=value))
(work/'case.json').write_text(json.dumps(model))
dynamic=transfer('dynamic',lambda i:100000.,lambda i:p0)
(dynamic/'state.txt').write_text('HUNDUN_PDF_TRANSFER 2\n8 8 8 17 .001 1e-5 100000 2 7 2\n'+
    ' '.join(species)+'\ntracer Z\n')
pack(dynamic/'passive.f64',[-.125,0.]*512)
run(dynamic,'format',2,False,native=True,failure='header status=1/24104')
run(dynamic,'dyn-history',2,False,native=True,version=2,failure='restore status=2/10217')
dynamic_seed,dynamic_audit=run(dynamic,'dynamic',2,native=True,version=2,initialize=True)
assert dynamic_audit['transfer_version']==2 and dynamic_audit['passive_scalar_order']==['Z','tracer']
assert dynamic_audit['model_history_policy']=='initialize_target_model'
assert dynamic_audit['history']=='current_state_v6_model_initialization'
assert dynamic_audit['model_initialization']==dict(model='dyn711_v1',flow_step=17,
    initial_kappa=.2,initial_mixing_coefficient=8.,statistics_calls=0,flow_step_mod4=1)
pressure_records(dynamic_seed,lambda i:100000.,(0.,-.125))
dynamic_run=work.with_name(work.name+'-dyn-run')
if dynamic_run.exists():shutil.rmtree(dynamic_run)
with (work/'dyn-resume.log').open('w') as log:
    result=subprocess.run(list(map(str,[mpi,'--oversubscribe','--bind-to','none','-n',4,
        application,'run',work,'--output',dynamic_run,'--steps',1,'--restart',dynamic_seed,
        '--output-interval',0,'--restart-interval',1,'--diagnostics-interval',1])),stdout=log,stderr=log)
assert result.returncode==0,(work/'dyn-resume.log').read_text()[-16000:]
dynamic_generation=dynamic_run/'Restart'/(dynamic_run/'Restart/current').read_text().strip()
dynamic_header=struct.unpack_from('<8sIIiiiQQQdddQQI',(dynamic_generation/'manifest.bin').read_bytes())
assert dynamic_header[12]==18
# Malformed named payloads fail before a checkpoint is published.
pack(dynamic/'passive.f64',[float('nan'),0.]*512)
run(dynamic,'badscalar',2,False,native=True,version=2,failure='reconstruct status=1/24107')
pack(dynamic/'passive.f64',[-.125,0.]*512)
model['reaction']['ensemble']['tcr']=dict(model='cdphyso_dynamic_v1',mode='experimental',
    fuel='C12H23',weak_rate_threshold=1e-12)
(work/'case.json').write_text(json.dumps(model))
cf_seed,cf_audit=run(dynamic,'cf',2,native=True,version=2,initialize=True)
assert cf_audit['model_initialization']==dict(model='cdphyso_dynamic_v1',flow_step=17,
    initial_kappa=1.,initial_mixing_coefficient=8.,statistics_calls=None,flow_step_mod4=1)
pressure_records(cf_seed,lambda i:100000.,(0.,-.125))
cf_run=work.with_name(work.name+'-cf-run')
if cf_run.exists():shutil.rmtree(cf_run)
with (work/'cf-resume.log').open('w') as log:
    result=subprocess.run(list(map(str,[mpi,'--oversubscribe','--bind-to','none','-n',4,
        application,'run',work,'--output',cf_run,'--steps',1,'--restart',cf_seed,
        '--output-interval',0,'--restart-interval',1,'--diagnostics-interval',1])),stdout=log,stderr=log)
assert result.returncode==0,(work/'cf-resume.log').read_text()[-16000:]
cf_generation=cf_run/'Restart'/(cf_run/'Restart/current').read_text().strip()
cf_header=struct.unpack_from('<8sIIiiiQQQdddQQI',(cf_generation/'manifest.bin').read_bytes())
assert cf_header[12]==18
report=dict(passed=True,source_pressure_range=[signed(0),signed(7)],
    fixed=audit,coupled=coupled_audit,source_ranks=[1,2,4],pressure_readback='exact',
    public_import=dict(format='pdf-transfer-v1',source_unchanged=True,path_and_option_rejections=6,
                       empty_inventory_rejected=True),
    passive_import=dict(format='pdf-transfer-v2',model='dyn711_v1',passives=['Z','tracer'],
                        source_order=['tracer','Z'],readback='exact',source_ranks=2,restart_ranks=4,
                        accepted_step=dynamic_header[12],format_mismatch_rejected=True,nonfinite_scalar_rejected=True),
    dynamic_history=dict(model='dyn711_v1',policy='explicit_target_initialization',
                         implicit_initialization_rejected=True,format=6,flow_step=17,statistics_calls=0,
                         initial_kappa=.2,initial_cphi=8.,accepted_step=dynamic_header[12]),
    cf_history=dict(model='cdphyso_dynamic_v1',policy='explicit_target_initialization',
                    phase=1,initial_kappa=1.,initial_cd=8.,accepted_step=cf_header[12]),
    native_recovery=dict(source_step=17,accepted_step=header[12],accepted_time=header[9],source_ranks=2,restart_ranks=4),
    binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
    application_sha256=hashlib.sha256(application.read_bytes()).hexdigest())
(work/'result.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
