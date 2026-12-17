"""S30: reconstruct the actual discrete K400 with inherited S24 analytic budgets.
Certificate is conditional: no proof of applicability of the debits to N1000.
Run with directory containing the authenticated original packages and extracted sources.
"""
import argparse,gzip,hashlib,json,os,sys,zipfile,subprocess,time
from fractions import Fraction as F
from pathlib import Path
from math import isqrt

PKG={'S20':'07f4e8cb519652a62a3ef4bb57d72ddad764dec731d58fb432d6745b4bb86567','S24':'a12edfdfd45ed483261452e3d03aafdaef5b2063492371d32f97e37c571b796c','S26':'0a6126497942b3877cd9d477044f5b2a0eb2844a25e64b94b09323b98cf822f3'}
BLOCKS=[['7215b32b38e6df89472807e822689bd4607d04e7f65bbef9faaa253c61a90997','2c50a52542feff64b671f60701033e2a7901e36f33950a40a449c7c9d92690ad'],['41dcd4d241aad46ce17ebd868425944116eb84fa922a8be29977de0f0482379e','ac0a7a04fa60f771a61d498374c5b3c836ff180939e4c927e25104489e5a6e10']]
FACTOR='1c766657ad1b5946232969fdc7528e8e302271a8d0c3893fe84e5be1cc03cc35'
R='fcbd11caa46ecda028944f2477325593722317989c279134a204793f1d7f7d40'
GEO='86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a'
JHASH='38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82'
S=1<<768
def need(ok,msg):
    if not ok: raise ArithmeticError(msg)
def h(b):return hashlib.sha256(b).hexdigest()
def pin(p,hash):
    b=p.read_bytes();need(h(b)==hash,'SHA '+str(p));return b
def dump(p,d):
    b=(json.dumps(d,sort_keys=True,separators=(',',':'))+'\n').encode()
    if p.suffix=='.gz':b=gzip.compress(b,compresslevel=1,mtime=0)
    p.write_bytes(b);return h(b)
def ij(x):
    a,b=x
    def end(v,upper):
        m,e=int(v[0]),int(v[1])+768
        return m<<e if e>=0 else (-(-m//(1<<-e)) if upper else m//(1<<-e))
    return end(a,False),end(b,True)
def same_prefix(A,B):
    return all(max(A[i][j][0],B[i][j][0])<=min(A[i][j][1],B[i][j][1]) for i in range(len(B)) for j in range(len(B)))
def join(old,mixed,new):
    return [list(a)+list(b) for a,b in zip(old,mixed,strict=True)]+[list(b)+list(a) for a,b in zip(new,zip(*mixed),strict=True)]
def main(root,out,parity):
    out.mkdir(parents=True,exist_ok=True)
    s24=root/'NUMERIA_V186S24'; s26=root/'NUMERIA_V186S26'
    sys.path[:0]=[str(s24),str(s26)]
    from codec import unpack
    from two_level import PINS20,PINS24,row_floor,reduce,propose
    from schur750 import transform
    from directional import gram_gmp,normalized_cross
    from fixed_schur import Lattice,sym
    from witness750 import reconstruct
    t=Lattice(768)
    for v,sha in PKG.items():
        p=root/f'NUMERIA_V186{v}.zip'
        if not p.exists():p=root.parent.parent/'ancestors'/p.name
        pin(p,sha)
    receipt=json.loads((s24/'RECEIPT.json').read_text())
    need(receipt['witness_sha256']==PINS24,'S24 witness receipt')
    # Verify both transport archives and exact member hashes (stream independent of gzip representation).
    pin(root/'v108_candidate_actions.zip',FACTOR)
    with zipfile.ZipFile(root/'v108_candidate_actions.zip') as z:
        b=z.read('v108-reusable-congruence.json.gz');need(h(b)==R,'R member')
    sectors=json.loads(gzip.decompress(b))['parities'];del b
    pin(root/'J3600.zip',GEO)
    with zipfile.ZipFile(root/'J3600.zip') as z:
        b=z.read('J3600.json');need(h(b)==JHASH,'J member')
    jdata=json.loads(b)['J'];del b
    print('transport verified',flush=True)
    for p in parity:
        start=time.monotonic()
        def stage(k):
            return json.loads(gzip.decompress(pin(s24/f'SCHUR_P{p}.{k}.json.gz',receipt['stage_pins'][p][k])))
        old=json.loads(pin(root/f'NUMERIA_V186S20/WITNESS_P{p}.json',PINS20[p]))
        w=json.loads(pin(s24/f'WITNESS_P{p}.json',PINS24[p]))
        tr=stage('transform');cc0=stage('CC')['CC'];z0=stage('Z');zz0=stage('ZZ')['ZZ']
        gamma,nu,c,e=[F(tr[k+'_exact']) for k in ('gamma','nu','c','e')]
        k=z0['k'];theta=F(w['theta'])
        K0,h0=reconstruct(t,tr['D'],tr['G'],cc0,zz0,k,gamma,nu,c,e,theta)
        need(K0==w['K'] and h0==F(w['h_exact']),'reconstruct frozen K150 exactly')
        g_old=row_floor(K0,w['W']);need(g_old>0 and F(g_old,S*(1<<80))==F(w['floor_exact']),'replay W150')
        g75=row_floor([a[:75] for a in K0[:75]],old['W']);need(g75>0,'revalidate W75')
        print(p,'historic replay',float(F(g_old,S*(1<<80))),flush=True)
        for q,ha in zip('BD',BLOCKS[p]):
            b1=pin(root/'codex'/f'p{p}-{q}.nmrd1.gz',ha)
            b2=pin(root/'s29'/'consolidated'/f'RAW1000_{p}_{q}.bin.gz',ha)
            need(b1==b2,'S27C/S29 byte match')
            if q=='B':B=unpack(b1,762,250)
            else:Dnew=unpack(b1,250,250)
        need(all(Dnew[i][j]==Dnew[j][i] for i in range(250) for j in range(i)),'raw D symmetry')
        raw=[[[str(a),-768],[str(b),-768]] for row in B[:612] for a,b in row]
        Cnew,nc=transform(t,raw,sectors[p],250);del raw
        C=[a+b for a,b in zip(tr['C'],Cnew,strict=True)]
        D=join(tr['D'],B[612:],Dnew)
        print(p,'cross transformed',nc,flush=True)
        Znew,k2,nz=normalized_cross(sectors[p],Cnew,nu);need(k==k2,'normalization')
        Z=[a+b for a,b in zip(z0['Z'],Znew,strict=True)]
        print(p,'normalized cross',nz,flush=True)
        CC,ncc=gram_gmp(C);ZZ,nzz=gram_gmp(Z)
        need(same_prefix(CC,cc0) and same_prefix(ZZ,zz0),'Gram prefix overlap')
        # Keep old endpoints for the historical principal block, not just overlapping eigenvalues.
        for M,M0 in ((CC,cc0),(ZZ,zz0)):
            for i in range(150):M[i][:150]=M0[i]
        J=[[ij(x) for x in row] for row in jdata[p][:400]]
        need(len(J)==400 and all(len(row)==12 for row in J),'J size')
        JT=list(zip(*J))
        JG=[[t.sub((S,S) if i==j else (0,0),t.dot(J[i],J[j])) for j in range(400)] for i in range(400)]
        small=[[t.sub((S,S) if i==j else (0,0),t.dot(JT[i],JT[j])) for j in range(12)] for i in range(12)]
        gl=t.lower(small);need(gl>0,'rank12 metric floor')
        need(same_prefix(JG,tr['G']),'J metric prefix')
        for i in range(150):JG[i][:150]=tr['G'][i]
        G=sym(JG)
        print(p,'Grams & metric',ncc,nzz,float(F(gl,S)),flush=True)
        a=gamma-e;hh=theta*a/nu;b=a-hh*nu
        need(a>0 and b>0 and c>hh>=0,'scalar premises')
        ac,ec,dc,zc=(t.enc(str(v)) for v in (a,e,c-hh,hh*F(2)**(2*k)/(a*b)))
        K=sym([[t.sub(t.sub(t.add(D[i][j],t.mul(dc,G[i][j])),ec if i==j else (0,0)),t.add(t.div(CC[i][j],ac),t.mul(zc,ZZ[i][j]))) for j in range(400)] for i in range(400)])
        need(all(tuple(K[i][j])==tuple(K0[i][j]) for i in range(150) for j in range(150)),'K150 principal block unchanged')
        kfile=out/f'K400_P{p}.json.gz'
        kh=dump(kfile,{'schema':'NUMERIA.V186S30.K400.INHERITED.1','parity':p,'bits':768,'K':K,'theta':str(theta),'h_exact':str(hh),'e_exact':str(e),'analytic_debits_extended_to_N1000_certified':False,'factor_sha256':R,'geometry_sha256':JHASH,'raw_block_sha256':BLOCKS[p]})
        res={'parity':p,'K400_sha256':kh,'K150_reconstructed_exact':True,'K150_prefix_identical':True,'W75_on_K150_floor_exact':str(F(g75,S*(1<<80))),'W150_floor_exact':str(F(g_old,S*(1<<80))),'metric400_floor_exact':str(F(gl,S)),'cross_checks':nc,'normalized_cross_checks':nz,'gram_checks':ncc+nzz,'inherited_e_exact':str(e),'inherited_h_exact':str(hh),'analytic_debits_extended_to_N1000_certified':False,'schur400_inherited_budgets_positive':False,'L2_certified':False,'L3_certified':False,'RH_certified':False}
        dump(out/f'RESULT_P{p}.json',res);print(p,'K400 saved',kh,flush=True)
        # Exact two-level minorant, actual 150+250. Failure of the conservative
        # inverse bound is only inconclusive; no use of floating spectra as proof.
        try:
            red,g=reduce(K,w['W']);need(g==g_old,'current head floor')
            rh=dump(out/f'SCHUR250_P{p}.json.gz',{'parity':p,'bits':768,'R':red,'K400_sha256':kh,'head_floor_exact':str(F(g,S*(1<<80)))})
            v=propose(red)
            floor=row_floor(red,v);need(floor>0,'Schur250 witness inconclusive')
            wh=dump(out/f'W250_P{p}.json.gz',{'parity':p,'W':v,'W_bits':40,'R_sha256':rh,'floor_exact':str(F(floor,S*(1<<80)))})
            res.update(schur400_inherited_budgets_positive=True,schur250_floor_exact=str(F(floor,S*(1<<80))),schur250_sha256=rh,witness250_sha256=wh)
            print(p,'conditional Schur PASS',float(F(floor,S*(1<<80))),flush=True)
        except Exception as ex:
            res['schur_inconclusive_reason']=str(ex);print(p,'Schur inconclusive',repr(ex),flush=True)
        res['elapsed_seconds']=round(time.monotonic()-start,3)
        dump(out/f'RESULT_P{p}.json',res)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('root',type=Path);ap.add_argument('out',type=Path);ap.add_argument('--parity',type=int,choices=[0,1]);a=ap.parse_args();main(a.root.resolve(),a.out.resolve(),[a.parity] if a.parity is not None else [0,1])
