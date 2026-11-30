from focussearch import *
from inspect import getsource
# The two ternary relations, when present, restrict every remaining column's
# original 10-bit exceptional incidence together with its binary weight class.
osource=getsource(Frame).replace("self.j=j;self.g=g","self.j='match'+str(case);self.g=g")
osource=osource.replace("self.natom=len(ks)","""allowed=set(json.loads(Path('matching-ternary.json').read_text())[case][0])
    self.types=ks=[(c,m)for c,m in ks if 1024*c+m in allowed];self.ix={k:i for i,k in enumerate(ks)}
    ar=np.array(list(allowed));S=np.zeros(2048,bool);S[ar]=True
    self.grp=self.grp[np.all(S[self.grp[:,ar%1024]+1024*(ar//1024)],axis=1)]
    self.natom=len(ks)""")
exec(osource)
if __name__=='__main__':
 for case in map(int,sys.argv[3:]):Frame(0).run(int(sys.argv[2]),sys.argv[1])

