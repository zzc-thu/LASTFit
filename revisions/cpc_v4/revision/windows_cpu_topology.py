"""Physical-core CPU lists for disjoint local MPI jobs on this Windows host."""
import ctypes as ct,ctypes.wintypes as wt
class DATA(ct.Union):_fields_=[('reserved',ct.c_ulonglong*2)]
class INFO(ct.Structure):_fields_=[('mask',ct.c_size_t),('relationship',wt.DWORD),('data',DATA)]
def physical_core_cpu_lists():
 k=ct.WinDLL('kernel32',use_last_error=True);f=k.GetLogicalProcessorInformation
 f.argtypes=[ct.c_void_p,ct.POINTER(wt.DWORD)];f.restype=wt.BOOL
 n=wt.DWORD();f(None,ct.byref(n));assert n.value>0
 buf=ct.create_string_buffer(n.value);assert f(buf,ct.byref(n))
 size=ct.sizeof(INFO);assert n.value%size==0
 cores=[]
 for offset in range(0,n.value,size):
  item=INFO.from_buffer_copy(buf.raw[offset:offset+size])
  if item.relationship==0:cores.append([i for i in range(64) if int(item.mask)&(1<<i)])
 assert len(cores)>=8 and all(cores)
 selected=sorted(c[0] for c in cores)
 return dict(physical_cores=cores,coarse_cpus=selected[:4],fine_cpus=selected[4:8])
if __name__=='__main__':
 import json
 print(json.dumps(physical_core_cpu_lists()))
