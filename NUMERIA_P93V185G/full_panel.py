"""One complete 144-node panel with a bound GL144 rule.
A separate workflow job per panel avoids treating partial nodal pilots as
completed panels. Raw B and D are emitted; archived C comparison requires
the original factor in the local verifier.
"""
import argparse
import json
from pathlib import Path
from NUMERIA_P93V185E import arb_pilot as pilot
from NUMERIA_P93V185G.bound_rule import bound_nodes
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--prepared',type=Path,required=True)
    a.add_argument('--out',type=Path,required=True)
    a.add_argument('--panel',type=int,required=True)
    args=a.parse_args()
    if not 0<=args.panel<349:
        raise ValueError('panel index')
    args.out.mkdir(parents=True,exist_ok=True)
    # The rule verification executes within pilot's 768-bit context;
    # the root proposals use a separate 1024-bit context.
    def gate(_):
        nodes,report=bound_nodes()
        path=args.out/'GL144-binding.json'
        pilot.atomic(path,(json.dumps(report,sort_keys=True,indent=2)+'\n').encode())
        return nodes,True
    pilot.nodes_and_rule=gate
    report=pilot.run(args.prepared,args.out,(args.panel,),tuple(range(144)),'cylindrical')
    if not report['GL144_source_binding'] or report['quadrature_nodes_evaluated']!=144:
        raise ArithmeticError('full-panel gate')
    print(json.dumps(report,sort_keys=True,indent=2))
if __name__=='__main__':
    main()
