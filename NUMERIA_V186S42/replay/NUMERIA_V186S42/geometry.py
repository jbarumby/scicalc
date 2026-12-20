"""Authenticate and compare the J3600/J400 historical bridge inputs."""
import argparse
from hashlib import file_digest,sha256
import gzip
import json
from pathlib import Path
from struct import unpack
from zipfile import ZipFile

J3600_PIN="86c2424511cb0d462dee7273ed85760255643db13aad1985132ec19009a4806a"
J3600_MEMBER="38cf8e9e007a13427b3d0f8173b15a000ee8f0817d8df4225a097889f4691c82"
PORTABLE_PIN="f4c517d515ff20eddaae2881156fa7485cc3b379a50c7afdf26e12b8d3a90738"
J400_PINS=("930dbd7cf5a0c14d2783ce0fb6e44d3da83819ae43d9d7474a8cea2484b6031d",
           "11150ab2f47ae0a34be3066a7f6c16529ff86267d4c2ff44fc68d078c274d835")


def check(ok,context):
    if not ok:
        raise ArithmeticError(context)


def check_file(path,pin):
    with path.open("rb") as f:
        check(file_digest(f,"sha256").hexdigest()==pin,"archive SHA-256 mismatch")


def lattice(interval):
    def round_to_grid(pair,upper):
        m,e=int(pair[0]),int(pair[1])+768
        if e>=0:
            return m<<e
        return -((-m)//(1<<-e)) if upper else m//(1<<-e)
    return round_to_grid(interval[0],False),round_to_grid(interval[1],True)


def endpoint(stream):
    wire=stream.read(101)
    check(len(wire)==101 and wire[-1]<=100,"NMRD1 framing")
    k=wire[-1]
    width=stream.read(k)
    check(len(width)==k and (not k or width[0]),"canonical NMRD1 width")
    lo=int.from_bytes(wire[:100],"big",signed=True)
    hi=lo+int.from_bytes(width,"big")
    check(-(1<<799)<=lo<=hi<1<<799,"endpoint range")
    return lo,hi


def metric_floor(rows):
    """Gershgorin lower bound on I-J*J in exact 2^-1536 units."""
    scale=1<<1536
    diagonal=[scale-sum(max(abs(row[i][0]),abs(row[i][1]))**2 for row in rows)
              for i in range(12)]
    radius=[0]*12
    for i in range(12):
        for j in range(i):
            low=high=0
            for row in rows:
                pairs=[a*b for a in row[i] for b in row[j]]
                low+=min(pairs)
                high+=max(pairs)
            r=max(abs(low),abs(high))
            radius[i]+=r
            radius[j]+=r
    floor=min(a-b for a,b in zip(diagonal,radius,strict=True))
    check(floor>0,"metric floor")
    return floor


def compare(j3600,portable,prepared):
    check_file(j3600,J3600_PIN)
    check_file(portable,PORTABLE_PIN)
    with ZipFile(j3600) as source:
        check(source.namelist()==["J3600.json"],"J3600 membership")
        raw=source.read("J3600.json")
        check(sha256(raw).hexdigest()==J3600_MEMBER,"J3600 member SHA-256")
        data=json.loads(raw)
        records=data["J"]
        check(data["N"]==3600 and data["dimension"]==3000 and data["rank"]==12,
              "historical degrees and dimension")
    with ZipFile(prepared) as z:
        check(sorted(z.namelist())==["nodes.json","refined-gram.json"],"V97 prepared membership")
        nodes=sha256(z.read("nodes.json")).hexdigest()
        gram=sha256(z.read("refined-gram.json")).hexdigest()
        check(nodes==data["source_nodes_sha256"] and gram==data["gram_sha256"],
              "J3600 dependencies vs authenticated V97 prepared archive")
    check(len(records)==2,"J3600 parity count")
    results=[]
    with ZipFile(portable) as z:
        check(len(z.namelist())==len(set(z.namelist())),"duplicate portable ZIP member")
        for p,checksum in enumerate(J400_PINS):
            name=f"data/J400/J400-p{p}.nmrd1.gz"
            wire=z.read(name)
            check(sha256(wire).hexdigest()==checksum,"J400 member SHA-256")
            check(len(records[p])==3000 and all(len(row)==12 for row in records[p]),"J3600 dimensions")
            outcomes={"equal":0,"overlap":0,"disjoint":0,
                      "J3600_contains_J400":0,"J400_contains_J3600":0}
            fixed=[]
            direct=[]
            with z.open(name) as source, gzip.GzipFile(fileobj=source) as stream:
                check(stream.read(6)==b"NMRD1\0","NMRD1 marker")
                check(unpack(">III",stream.read(12))==(768,400,12),"J400 dimensions")
                for row in records[p][:400]:
                    fixed.append([])
                    direct.append([])
                    for v in row:
                        left,right=lattice(v)
                        a,b=endpoint(stream)
                        fixed[-1].append((a,b))
                        direct[-1].append((left,right))
                        check(left<=right,"J3600 endpoints")
                        outcomes["equal"]+=int((left,right)==(a,b))
                        outcomes["J3600_contains_J400"]+=int(left<=a<=b<=right)
                        outcomes["J400_contains_J3600"]+=int(a<=left<=right<=b)
                        match=max(a,left)<=min(b,right)
                        outcomes["overlap"]+=int(match)
                        outcomes["disjoint"]+=int(not match)
                check(stream.read(1)==b"","trailing NMRD1 bytes")

            floor=metric_floor(direct)
            old=metric_floor(fixed)
            check(floor>=old,"Gershgorin floor cannot decrease on nested recintos")
            results.append({"parity":p,"entries_compared":4800,**outcomes,
                            "direct_G400_floor_dyadic":[str(floor),-1536],
                            "portable_G400_floor_dyadic":[str(old),-1536],
                            "G400_gain_dyadic":[str(floor-old),-1536]})
    return {"schema":"NUMERIA.V186S42.S30.GEOMETRY.1","precision_lattice_bits":768,
            "source_artifact_id":16934648325,"nodes_sha256":nodes,"Gram_sha256":gram,"J3600_rows_per_parity":3000,"J3600_zip_sha256":J3600_PIN,"J3600_member_sha256":J3600_MEMBER,
            "J400_zip_sha256":PORTABLE_PIN,"J400_members_sha256":J400_PINS,"results":results,
            "same_recintos":all(x["equal"]==x["entries_compared"] for x in results),
            "S30_operator_identity_certified":False,"L2_certified":False,"L3_certified":False,"RH_certified":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("J3600",type=Path)
    p.add_argument("portable",type=Path)
    p.add_argument("prepared",type=Path)
    args=p.parse_args()
    print(json.dumps(compare(args.J3600,args.portable,args.prepared),sort_keys=True,indent=2))
