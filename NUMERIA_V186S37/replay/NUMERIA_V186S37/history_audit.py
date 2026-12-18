"""Auditoria independente de quadratura histórica e do orçamento beta."""
import argparse
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import zipfile

from flint import arb, ctx, fmpq


BETA_PIN = '6b3d0923571b9fd66031ce918b121e1adbf7fa426d139fd3f5fad145f2cf3adf'
GEOMETRY_PIN = '86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a'
RULE_PIN = '492462a3d23b48aa0383b8cbdebe26de2a1eb482b15f738b81c8aaf18be18fd5'
SCHEDULE_PIN = '3e8b9fe980436e7e6be240c44f91d89cb0cdcbf8672ffcd0b98a94c475f06539'
RAW_PIN = '56289bd84623e309b797778d49a8220098b3adcedbaae9fdbe2e794586989454'
RAW_MEMBERS = {
    'p0-B.nmrd1.gz':'7215b32b38e6df89472807e822689bd4607d04e7f65bbef9faaa253c61a90997',
    'p0-D.nmrd1.gz':'2c50a52542feff64b671f60701033e2a7901e36f33950a40a449c7c9d92690ad',
    'p1-B.nmrd1.gz':'41dcd4d241aad46ce17ebd868425944116eb84fa922a8be29977de0f0482379e',
    'p1-D.nmrd1.gz':'ac0a7a04fa60f771a61d498374c5b3c836ff180939e4c927e25104489e5a6e10',
}
PRIMES = ((2,2),(3,3),(4,2),(5,5),(7,7),(8,2),(9,3),(11,11),(13,13),(16,2),(17,17),(19,19))
BANDS = (0,500,1000,2000,3000,4000,4250,4500)
RHO = 4
ORDER = 144
A_HI = F(196,125)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def ball(value):
    value = F(value)
    return arb(fmpq(value.numerator, value.denominator))


def pin_file(path):
    with path.open('rb') as inp:
        return hashlib.file_digest(inp, 'sha256').hexdigest()


def schedule():
    cuts = sorted({*(F(i,4) for i in range(65)), *range(16,4500,16), *BANDS})
    panels = [(F(l),F(r),next(i for i in range(7) if BANDS[i]<=l<r<=BANDS[i+1]))
              for l,r in zip(cuts,cuts[1:])]
    rows = [[str(l),str(r),i] for l,r,i in panels]
    digest = hashlib.sha256(json.dumps(rows, separators=(',',':')).encode()).hexdigest()
    require(digest==SCHEDULE_PIN and len(rows)==349, 'historical canonical schedule')
    return panels


def verify_moments():
    nodes=sorted((arb.legendre_p_root(ORDER,i,weight=True) for i in range(ORDER)), key=lambda pair:pair[0].mid())
    require(all(w>0 and abs(x)<1 for x,w in nodes), 'unsigned or out-of-panel GL144 node')
    require(all(x<y for (x,_),(y,_) in zip(nodes,nodes[1:])), 'GL144 roots not separated')
    terms=[w for _,w in nodes]
    for degree in range(2*ORDER):
        expected=arb(0) if degree%2 else 2/arb(degree+1)
        require(sum(terms,arb(0)).contains(expected), f'GL144 moment degree {degree}')
        terms=[term*x for term,(x,_) in zip(terms,nodes,strict=True)]
    return len(nodes),2*ORDER


def beta_widths(path):
    raw=path.read_bytes()
    require(hashlib.sha256(raw).hexdigest()==BETA_PIN, 'V129 beta bytes')
    records=json.loads(raw)['coefficients']
    require([r['j'] for r in records]==list(range(7)), 'seven beta bands')
    betas=[]; widths=[]
    for row in records:
        b=F(row['beta_exact_fraction'])
        low=F(row['mpfr_lower_exact_binary_fraction'])
        high=F(row['mpfr_upper_exact_binary_fraction'])
        require(0<low<=b<=high, 'directed MPFR beta enclosure')
        betas.append(b)
        widths.append(max(high-b,b-low))
    return betas,widths


def envelope(panels, betas):
    # Draw independent real-part and modulus bounds on both shifted digamma arguments.
    ordinary = [arb(0), arb(0)]
    unweighted = [arb(0), arb(0)]
    volume = [F(0),F(0)]
    weighted_volume = F(0)
    pi=arb.pi()
    caps = (100,10**41)
    for lo,hi,band in panels:
        length = hi-lo
        height, rim = 15*length/16, 9*length/16
        high_band = int(lo>=16)
        shift = 8*high_band
        real_min = F(1,4)+shift-height/2
        require(real_min>0 and (not shift or lo>rim), 'ellipse intersects a digamma pole')
        abs_max = F(1,4)+shift+(hi+rim+height)/2
        lo_ball=ball(real_min)
        log_bound=max(ball(abs_max).log().upper(),(-lo_ball.log()).upper())+pi/2
        digamma=log_bound+1/(2*lo_ball)+1/(12*lo_ball**2)
        if shift:
            digamma+=ball(2*shift/(lo-rim))
        primes=sum((2*arb(r).log()/arb(q).sqrt()
                    *(arb(q).log()*ball(height)).cosh() for q,r in PRIMES),arb(0))
        kernel=2*ball(A_HI)/pi*(2*ball(A_HI*height)).exp()
        regular=kernel*(digamma+pi.log()+2+primes)
        require(regular<caps[high_band] and kernel<caps[high_band], 'Bernstein envelope')
        ordinary[high_band]=max(ordinary[high_band],regular.upper())
        unweighted[high_band]=max(unweighted[high_band],kernel.upper())
        volume[high_band]+=length
        weighted_volume+=length*caps[high_band]*betas[band]
    require(volume==[16,4484], 'interval coverage')
    factor=F(16,3*RHO**(2*ORDER))
    return factor*sum(v*c for v,c in zip(volume,caps,strict=True)),factor*weighted_volume,ordinary,unweighted


def exact_dyadic(x):
    mantissa, exponent = x.man_exp()
    return [str(mantissa),int(exponent)]


def digest_raw_zip(path):
    require(pin_file(path)==RAW_PIN, 'S27C raw ZIP SHA-256')
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        require(len(names)==len(set(names)) and set(RAW_MEMBERS).issubset(names), 'raw ZIP members')
        for name,digest in RAW_MEMBERS.items():
            with archive.open(name) as inp:
                require(hashlib.file_digest(inp, 'sha256').hexdigest()==digest, f'raw member {name}')
    return RAW_MEMBERS


def audit(beta, raw_zip):
    panels=schedule()
    betas,widths=beta_widths(beta)
    for bits in (128,256,512,768):
        try:
            with ctx.workprec(bits):
                root_count,n_moments=verify_moments()
                regular,directional,reg_bounds,kernel_bounds=envelope(panels,betas)
                reg_display=[exact_dyadic(v) for v in reg_bounds]
                kern_display=[exact_dyadic(v) for v in kernel_bounds]
            break
        except ArithmeticError:
            if bits==768:
                raise
    return {
        'schema':'NUMERIA.V186S37.HISTORICAL_BINDING_AUDIT.1',
        'S30_source_commit':'8ffa8460c06bce245d6680110699a99ece3f2bf4',
        'rule_document_sha256_reference':RULE_PIN,
        'canonical_schedule_sha256':SCHEDULE_PIN,
        'panels':len(panels),
        'arb_bits':bits,
        'roots_separated':root_count,
        'positive_weight_moments_enclosed':n_moments,
        'regular_error_upper_exact':str(regular),
        'directional_error_upper_exact_historical_max_beta':str(regular*max(betas)),
        'directional_error_upper_exact_bandwise':str(directional),
        'regular_bernstein_upper_dyadic':reg_display,
        'energy_bernstein_upper_dyadic':kern_display,
        'beta_V129_byte_PIN':BETA_PIN,
        'max_beta_rounding_difference_upper_exact':str(max(widths)),
        'physical_discrete_beta_bridge_if_weights_and_endpoints_match_exact':str(max(widths)*(1+regular)),
        'raw_S27C_archives_stream_verified':digest_raw_zip(raw_zip) if raw_zip else None,
        'historical_assembled_matrix_reconstructed':False,
        'historical_GL_application_and_matrix_action_verified':False,
        'L2_certified':False,'L3_certified':False,'RH_certified':False,
    }


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--beta',required=True,type=Path)
    p.add_argument('--raw-zip',type=Path)
    args=p.parse_args()
    print(json.dumps(audit(args.beta,args.raw_zip),sort_keys=True,indent=2))
