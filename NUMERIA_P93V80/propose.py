"""Floating-point proposal only: replay all cells and gaps before use."""
import numpy as np
from math import log,sqrt,pi
import csv,argparse
from pathlib import Path
P=((2,2),(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13),(16,2),(17,17))
START=4500;STOP=6000000;SCALE=16
def generate(path):
    terms=[(log(q),2*log(p)/sqrt(q)) for q,p in P]
    curvature=sum(a*w*w for w,a in terms);counts=[0,0]
    with Path(path).open('w',newline='') as f:
        wr=csv.writer(f,lineterminator='\n');wr.writerow(['left16','right16','deficit_micro'])
        for begin in range(START*SCALE,STOP*SCALE,262144):
            ix=np.arange(begin,min(begin+262144,STOP*SCALE),dtype=np.int64)
            l=ix/SCALE;t=l+1/32
            prime=np.zeros(len(t));slope=np.zeros(len(t))
            for w,a in terms:
                prime+=a*np.cos(w*t);slope+=a*w*np.sin(w*t)
            arch=np.log(l/(2*pi))-2/l**2-1/(3*l)
            upper=2-arch+prime+np.abs(slope)/32+curvature/(2*32**2)
            cap=np.maximum(0,np.ceil(1e6*(upper+1e-5))).astype(np.int64)
            good=cap>0
            wr.writerows(zip(ix[good],ix[good]+1,cap[good]));counts[0]+=int(np.count_nonzero(good));counts[1]+=len(ix)
    return counts
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('out');a=p.parse_args();print(generate(a.out))
