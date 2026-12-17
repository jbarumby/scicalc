"""Replace inherited G150 prefix with the same authenticated J3600 metric used
in the new 250 coordinates; revalidate frozen W150 on the resulting current K.
No assumption of validity of the S24 floor on merely overlapping intervals.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,gzip,json,sys,zipfile
from assemble_real import S,GEO,JHASH,need,pin,h,ij,dump,same_prefix
def main(root,evidence,out):
    out.mkdir(parents=True,exist_ok=True)
    s24=root/'NUMERIA_V186S24';sys.path[:0]=[str(s24),str(root/'NUMERIA_V186S26')]
    from fixed_schur import Lattice,sym
    from witness750 import reconstruct
    from two_level import PINS24,row_floor,reduce,propose
    t=Lattice(768)
    pin(root/'J3600.zip',GEO)
    with zipfile.ZipFile(root/'J3600.zip') as z:
        b=z.read('J3600.json');need(h(b)==JHASH,'J3600 member')
    JALL=json.loads(b)['J'];del b
    receipt=json.loads((s24/'RECEIPT.json').read_text())
    for p in (0,1):
        oldres=json.loads((evidence/f'RESULT_P{p}.json').read_text())
        kd=json.loads(gzip.decompress(pin(evidence/f'K400_P{p}.json.gz',oldres['K400_sha256'])))
        K=kd['K']
        w=json.loads(pin(s24/f'WITNESS_P{p}.json',PINS24[p]))
        need([r[:150] for r in K[:150]]==w['K'],'historical prefix')
        def stage(k):
            return json.loads(gzip.decompress(pin(s24/f'SCHUR_P{p}.{k}.json.gz',receipt['stage_pins'][p][k])))
        tr=stage('transform');cc=stage('CC')['CC'];zz=stage('ZZ')
        gamma,nu,c,e=[F(tr[k+'_exact']) for k in ('gamma','nu','c','e')]
        J=[[ij(x) for x in row] for row in JALL[p][:150]]
        G=sym([[t.sub((S,S) if i==j else (0,0),t.dot(J[i],J[j])) for j in range(150)] for i in range(150)])
        need(same_prefix(G,tr['G']),'G150 prefix overlap')
        Knew,hh=reconstruct(t,tr['D'],G,cc,zz['ZZ'],zz['k'],gamma,nu,c,e,F(w['theta']))
        changes=sum(Knew[i][j]!=K[i][j] for i in range(150) for j in range(150))
        need(same_prefix(Knew,w['K']),'K150 overlap')
        # Replace the prefix by the newly evaluated J-based metric, not the old enclosure.
        for i in range(150):K[i][:150]=Knew[i]
        g=row_floor(Knew,w['W']);need(g>0,'frozen W150 on current K')
        kd.update(K=K,schema='NUMERIA.V186S30.K400.J400.1',metric_prefix='recomputed directly from authenticated J3600')
        kh=dump(out/f'K400_P{p}.json.gz',kd)
        print(p,'fresh metric head floor',float(F(g,S*(1<<80))),'changed',changes,flush=True)
        red,g2=reduce(K,w['W']);need(g==g2,'current head')
        rh=dump(out/f'SCHUR250_P{p}.json.gz',{'parity':p,'bits':768,'R':red,'K400_sha256':kh,'head_floor_exact':str(F(g,S*(1<<80)))})
        v=propose(red);f=row_floor(red,v);need(f>0,'new W250')
        wh=dump(out/f'W250_P{p}.json.gz',{'parity':p,'W':v,'W_bits':40,'R_sha256':rh,'floor_exact':str(F(f,S*(1<<80)))})
        oldres.update(K400_sha256=kh,K150_prefix_identical=(changes==0),K150_prefix_changed_entries=changes,metric_prefix_recomputed=True,W150_on_current_K150_floor_exact=str(F(g,S*(1<<80))),schur250_sha256=rh,witness250_sha256=wh,schur250_floor_exact=str(F(f,S*(1<<80))),previous_K400_sha256=oldres['K400_sha256'])
        dump(out/f'RESULT_P{p}.json',oldres)
        print(p,'fresh conditional Schur PASS',float(F(f,S*(1<<80))),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('root',type=Path);a.add_argument('evidence',type=Path);a.add_argument('out',type=Path);v=a.parse_args();main(v.root.resolve(),v.evidence.resolve(),v.out.resolve())
