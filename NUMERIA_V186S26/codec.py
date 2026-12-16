"""Canonical fixed-lattice format: signed lower endpoint, unsigned interval width."""
import gzip,struct
MAGIC=b'NMRD1\0';BITS=768;BYTES=100

def need(ok,msg):
    if not ok:raise ArithmeticError(msg)

def pack(rows,n,m):
    need(len(rows)==n and all(len(row)==m for row in rows),'shape')
    raw=bytearray(MAGIC+struct.pack('>III',BITS,n,m))
    for row in rows:
        for lo,hi in row:
            need(type(lo) is int and type(hi) is int and lo<=hi,'ordered endpoints')
            width=hi-lo;k=(width.bit_length()+7)//8
            need(-(1<<799)<=lo<1<<799 and hi<1<<799 and k<=BYTES,'endpoint overflow')
            raw.extend(lo.to_bytes(BYTES,'big',signed=True));raw.append(k);raw.extend(width.to_bytes(k,'big'))
    return gzip.compress(raw,compresslevel=1,mtime=0)

def unpack(data,n,m):
    raw=gzip.decompress(data);need(len(raw)>=18 and raw[:6]==MAGIC and struct.unpack('>III',raw[6:18])==(BITS,n,m),'header')
    out=[];i=18
    for _ in range(n):
        row=[]
        for _ in range(m):
            need(i+BYTES+1<=len(raw),'truncated endpoint');lo=int.from_bytes(raw[i:i+BYTES],'big',signed=True);k=raw[i+BYTES];i+=BYTES+1
            need(k<=BYTES and i+k<=len(raw) and (k==0 or raw[i]!=0),'width encoding');hi=lo+int.from_bytes(raw[i:i+k],'big');i+=k
            need(hi<1<<799,'upper overflow');row.append((lo,hi))
        out.append(row)
    need(i==len(raw),'trailing data');return out
