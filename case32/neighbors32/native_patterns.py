import ctypes as ct
from pathlib import Path
import numpy as np
library=ct.CDLL(str(Path(__file__).with_name('native_patterns.dylib').resolve()))
P=ct.POINTER(ct.c_int);library.column_patterns.argtypes=[ct.c_int]*4+[P,P,P,ct.c_int,P,ct.POINTER(ct.c_size_t)];library.column_patterns.restype=ct.POINTER(ct.c_uint8)
library.free_patterns.argtypes=[ct.c_void_p];library.free_patterns.restype=None
def patterns(st):
    def vec(x):return np.asarray(x,dtype=np.int32).ctypes.data_as(P)
    n=len(st.rows);count=ct.c_size_t()
    u=library.column_patterns(n,st.nb,st.p,len(st.edges),vec(st.counts),vec([sum(k<<i for i,k in enumerate(s))for s in st.types]),vec(st.edges),len(st.cats),vec(st.cats),ct.byref(count))
    try:return np.ctypeslib.as_array(u,shape=(count.value*n,)).reshape((-1,n)).astype(np.int64)
    finally:library.free_patterns(u)

