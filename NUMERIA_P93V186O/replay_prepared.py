"""V186-O: recompute the GL144 operators with the authenticated V97 basis.
The archive contains the old head, not independent regular/directional matrices.
Do not use it to compute the GL operators. Compare only after reconstruction.
"""
import sys,json,gzip,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import factorial
from flint import arb,arb_mat,ctx
from NUMERIA_P93V95A import pilot as P
from NUMERIA_P93V95A.nodes import configure,source
from NUMERIA_P93V85.prime23 import ball,prime_terms,scalar_budget,OMEGA,endpoint
from NUMERIA_P93V93B.joint import budget,sym,unpack
from NUMERIA_P93V88.gram import identity,matrix_bounds
from NUMERIA_P93V40.edge_sinc import endpoint_coefficients
from NUMERIA_P93V92.exact_decimal import fraction_from_text
def need(c,m):
    if not c:raise ArithmeticError(m)
def pin(p,h):
    b=Path(p).read_bytes();need(hashlib.sha256(b).hexdigest()==h,str(p));return b
def load(p):
    return json.loads(Path(p).read_text())
def dy(x):
    return F(int(x[0]))*F(2)**int(x[1])
def dump(p,v):
    Path(p).write_bytes(gzip.compress((json.dumps(v,separators=(',',':'))+'\n').encode(),mtime=0))
def main():
    sys.set_int_max_str_digits(0)
    mode=sys.argv[1]
    out=Path('prepared-head-results');out.mkdir(exist_ok=True)
    prep=json.loads(gzip.decompress(pin('prepared/prepared.json.gz','1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82')))
    gram=json.loads(pin('prepared/refined-gram.json','04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a'))
    nodes=json.loads(pin('prepared/nodes.json','1733f156e8f2c684d1304e81fc59d3e852f02ccb6236603ae5059121504cdc9a'))
    configure();width,src=source()
    need(width==F(prep['width_exact'])==F(gram['width_exact'])==F(nodes['width_exact']),'width')
    need(prep['modes']==600 and prep['rank']==12 and prep['bits']==768,'dimensions')
    for s,r in zip(src,nodes['blocks'],strict=True):
        need(s['block']==r['block'] and s['nodes']==[fraction_from_text(x) for x in r['nodes_exact']],'nodes')
        need([sum(map(abs,w)) for w in s['weights']]==[fraction_from_text(x) for x in r['weight_l1_exact']],'weights')
        need(s['errors']==[fraction_from_text(x) for x in r['source_errors_exact']],'errors')
    with ctx.workprec(768):
        a=ball(width);_,gamma,epsilon=scalar_budget(width,prime_terms());b=budget(width,gamma,epsilon)
        panels=list(P.split_panels())
        need(len(panels)==349 and panels[0][0]==0 and panels[-1][1]==4500,'panel count and support')
        need(all(x[1]==y[0] for x,y in zip(panels,panels[1:])),'panel partition')
        if mode=='control':
            P.split_panels=lambda:iter(panels[:1])
        else:need(mode=='full','mode')
        regs,rs,kerr,rerr,extra_edges,grams=P.low_and_bands(a,width,src,gram,600,b)
        need(kerr==F(prep['regular_operator_error_exact']) and rerr==F(prep['directional_operator_error_exact']),'GL144 exact budget')
        need(len(regs)==len(rs)==2,'both parities')
        edges=endpoint_coefficients(600,width=width,omega=OMEGA)
        z=a/2;scale=(arb.pi()/(2*z)).sqrt()
        poles=[scale*(2*a*(2*n+1)).sqrt()*z.bessel_i(arb(2*n+1)/2) for n in range(1200)]
        records=[]
        for p in (0,1):
            edge=arb_mat(612,1,list(edges[p])+extra_edges[p])
            pole=arb_mat(612,1,poles[p::2]+[arb(0)]*12)
            loss=dy(prep['parities'][p]['loss_before_ordinary_upper_dyadic'])
            reg,rs0=regs[p],rs[p]
            rec={'parity':p,'regular':matrix_bounds(reg),'directional':matrix_bounds(rs0),'pole':matrix_bounds(pole),'edge':matrix_bounds(edge),'loss_exact':str(loss)}
            if mode=='full':
                # V186-L nominal exceptional replay, with exact historical scalar error.
                summary=load('exceptional/summary.json')
                target=Path(f'exceptional/exceptional-{p}.json.gz')
                expected=summary['parities'][p]['matrix_sha256']
                data=json.loads(gzip.decompress(pin(target,expected)))
                need(data['dimension']==612 and data['parity']==p,'exceptional geometry')
                need(F(data['global_error_upper_exact'])==dy(prep['parities'][p]['exceptional_error_upper_dyadic']),'exceptional exact scalar error')
                X=arb_mat(612,612,[ball(F(lo)).union(ball(F(hi))) for row in data['nominal'] for lo,hi in row])
                H=sym(2*identity(612)+reg-X-rs0+2*(-1)**p*pole*pole.transpose()-(gamma+ball(b['edge']))*edge*edge.transpose()-ball(loss)*identity(612))
                old=unpack(prep['parities'][p]['head_before_ordinary'])
                contained=overlap=disjoint=0
                for i in range(612):
                    for j in range(612):
                        x,y=H[i,j],old[i,j]
                        contained+=bool(y.contains(x));overlap+=bool(x.overlaps(y));disjoint+=not x.overlaps(y)
                rec['reconstructed']=matrix_bounds(H)
                records.append({'parity':p,'entries':612**2,'contained':contained,'overlap':overlap,'disjoint':disjoint})
            dump(out/f'components-{p}.json.gz',rec)
        (out/'summary.json').write_text(json.dumps({'mode':mode,'panels':1 if mode=='control' else 349,'nodes':144 if mode=='control' else 349*144,'source_commit':'f0be347e9bf33ce37e1e094308253d61df189557','regular_error_exact':str(kerr),'directional_error_exact':str(rerr),'comparison':records,'head_identity_certified':False,'finite_weil_space_certified':False,'head650_release':False,'crossing_certified':False,'RH_certified':False},indent=2)+'\n')
        need(all(r['disjoint']==0 for r in records),'disjoint reconstructed head')
if __name__=='__main__':main()
