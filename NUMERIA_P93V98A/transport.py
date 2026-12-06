"""Certified coordinate embedding above the fixed localization cutoff.
No finite head positivity is inferred from this geometry audit.
"""
import argparse,json,hashlib,tempfile
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from flint import arb,arb_mat,ctx
from NUMERIA_P93V40.bessel_energy import bessels_at_point
from NUMERIA_P93V40.transfer import dyadic
from NUMERIA_P93V85.prime23 import ball,check,trial_width
from NUMERIA_P93V88.gram import identity,matrix_bounds,gram_floor
from NUMERIA_P93V89.provenance import enclosure
from NUMERIA_P93V89.basis import embedding
from NUMERIA_P93V93A.stable import frob,maxrad
from NUMERIA_P93V95A.nodes import configure,source,BITS,NODES
from NUMERIA_P93V96 import pilot as V96
from NUMERIA_P93V92.exact_decimal import fraction_from_text
CUTS=(800,1000,1500,2000,3000,3675)
LOCAL=600
RANK=12
SHA='4c4a7499c08f0549f950320a6e2c0e78466bb0a46d085b1985431b8951065126'

def archive(path):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==SHA,'pinned V96 preparation')
    with ZipFile(path) as z:
        names=z.namelist()
        check(len(names)==5 and set(names)=={'prepared.json.gz','release.json','refined-gram.json','nodes.json','replay.log'},'exact prepared members')
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)
            for name in names:(d/name).write_bytes(z.read(name))
            h,g,psha=V96.preflight(d)
            nodes=json.loads((d/'nodes.json').read_text())
    check(g['bits']==BITS and g['nodes_per_block']==NODES and F(g['width_exact'])==trial_width(),'source context')
    return g,nodes,psha

def unpack(rows):
    return arb_mat([[enclosure(x) for x in row] for row in rows])

def sym(A):
    check(A.nrows()==A.ncols(),'square')
    for i in range(A.nrows()):
        for j in range(i):A[i,j]=A[j,i]=A[i,j].intersection(A[j,i])
    return A

def transport(G600,L600,B):
    # B contains exact coefficient rows on modes 600,...,m-1.
    # G_m = G600 - B^T B. B intervals enclose true coefficients.
    G=sym(G600-B.transpose()*B)
    L,floor,pivots=gram_floor(G)
    Z1,Z2=embedding(L600,L,B)
    k=B.nrows()
    Z=arb_mat(k+RANK,RANK,Z1.entries()+Z2.entries())
    defect=sym(Z.transpose()*Z-identity(RANK))
    check(all(x.contains(0) for x in defect.entries()),'isometry algebra replay')
    return G,L,floor,Z,defect

def run(path,out):
    g,oldnodes,psha=archive(path)
    configure();width,src=source()
    check(F(g['width_exact'])==width,'same exact width')
    errors=[e for s in src for e in s['errors']]
    check([fraction_from_text(e) for e in g['source_interpolation_errors_exact']]==errors,'same exact source errors')
    check([fraction_from_text(t) for b in oldnodes['blocks'] for t in b['nodes_exact']]==[t for s in src for t in s['nodes']],'same rational nodes')
    nodes=[t for s in src for t in s['nodes']]
    out.mkdir(parents=True,exist_ok=True)
    with ctx.workprec(BITS):
        a=ball(width);W=arb_mat(RANK,len(nodes))
        for i,s in enumerate(src):
            for j,ws in enumerate(s['weights']):
                for k,w in enumerate(ws):W[4*i+j,i*NODES+k]=ball(w)
        last=2*CUTS[-1]-1
        norms=[(-1)**(n//2)*(2*a*(2*n+1)/arb.pi()).sqrt() for n in range(2*LOCAL,last+1)]
        samples=[arb_mat(len(nodes),CUTS[-1]-LOCAL) for _ in (0,1)]
        for i,t in enumerate(nodes):
            x=a*ball(t);values=bessels_at_point(x.mid(),last);err=arb(0,(x.rad()/2).upper())
            for p in (0,1):
                for j,n in enumerate(range(2*LOCAL+p,last+1,2)):
                    samples[p][i,j]=norms[n-2*LOCAL]*(values[n]+err)
        results=[]
        for p in (0,1):
            sec=g['parities'][p]['projected']
            check([s['removed_legendre_modes'] for s in sec]==[LOCAL,3675],'archived cut order')
            G600=unpack(sec[0]['gram_intervals']);L600,_,_=gram_floor(G600)
            B0=samples[p].transpose()*W.transpose()
            B=arb_mat(B0.nrows(),RANK,[B0[i,j]+arb(0,ball(errors[j]).upper()) for i in range(B0.nrows()) for j in range(RANK)])
            rows=[]
            for m in CUTS:
                D=arb_mat(m-LOCAL,RANK,[B[i,j] for i in range(m-LOCAL) for j in range(RANK)])
                G,L,floor,Z,defect=transport(G600,L600,D)
                if m==3675:
                    old=unpack(sec[1]['gram_intervals'])
                    check(all(x.overlaps(y) for x,y in zip(G.entries(),old.entries(),strict=True)),'independent final Gram overlap')
                rows.append({'modes':m,'gram_floor_lower_dyadic':dyadic(floor),'gram_intervals':matrix_bounds(G),
                             'L_intervals':matrix_bounds(L),'Z_tail_intervals':matrix_bounds(Z),
                             'isometry_defect_frobenius_upper_dyadic':dyadic(frob(defect)),
                             'Z_radius_upper_dyadic':dyadic(maxrad(Z)),
                             'isometry_exact_by_algebra':True,'archived_final_gram_overlap':m==3675})
                print(json.dumps({'parity':p,'modes':m,'gram_floor':float(floor),'defect_upper':float(frob(defect))}),flush=True)
            results.append({'parity':p,'cuts':rows})
    (out/'transport.json').write_text(json.dumps({'schema':'NUMERIA.P93V98A.LOCALIZATION_TRANSPORT.1',
       'source_prepared_sha256':psha,'source_zip_sha256':SHA,'bits':BITS,'local_modes':LOCAL,'rank':RANK,
       'parities':results,'all_embeddings_verified':True,'new_head_assembled':False,'crossing_certified':False},separators=(',',':'))+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();run(a.archive,a.out)
