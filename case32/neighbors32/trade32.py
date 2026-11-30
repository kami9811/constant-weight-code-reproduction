"""Pair filtering from a sparse signed trade with prescribed incidence on every row."""
from arc32 import *
from functools import lru_cache
import ctypes as ct
lib=ct.CDLL(str(Path(__file__).with_name('tradecut.dylib')))
lib.trade_pair.argtypes=[ct.c_int,ct.c_int,ct.c_void_p]+[ct.c_int]*5;lib.trade_pair.restype=ct.c_int
class Trades:
 def __init__(self,g):self.n=nbad(g);self.g=g;self.ed=np.asarray(g,np.int32)
 @lru_cache(maxsize=200000)
 def ok(self,c,m,d,z,t):return bool(lib.trade_pair(self.n,len(self.g),self.ed.ctypes.data,c,m,d,z,t+4-int(c==d==0)))

