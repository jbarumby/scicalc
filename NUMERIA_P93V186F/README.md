# NUMERIA P93–V186-F

A etapa parte da V186-E em `b25a8ea2690c23c7285003f14b12b793c7a7163e`. O método principal soma os seis painéis 103–108 antes de aplicar a congruência. A mesma parcela sai do orçamento de omissão localizada. Preservam-se a regra GL144, as perdas analíticas da cabeça V97 e o débito dos termos que permanecem fora dos blocos. [Teorema finito](PROOF.md) · [Identidade e sinais](OPERATOR_IDENTITY.md) · [Inclusão direta](DIRECT_OMISSION_INCLUSION.md)

## Evidências autenticadas

- Os seis ZIPs do CI 49049115564 produziram 864 índices de nós e 397.200 intervalos B/D verificados. A soma exata dos quatro blocos foi reproduzida em Python normal e otimizado. [Recibos de origem](omission-artifacts.json) · [Soma e hashes](omission-sum.json)
- A cota para as 95 omissões analíticas foi recalculada por desigualdades racionais, com a hipótese de geometria fixa e a cota de operador $\|R\|\le10^{57}$. Os limites são inferiores a $1{,}011\times10^{-31}$ no par e $3{,}590\times10^{-32}$ no ímpar. [Demonstração](ANALYTIC_CLOSURE.md) · [Racionais exatos](analytic-omissions.json)
- Os 11 ZIPs do CI 49048256822 passaram pela auditoria de transporte e pelo replay exato do ledger em cada lote e no acumulado. Os 20 novos painéis têm 2.880 índices de nós GL144 e 1.324.000 recintos B/D. O ledger consolidado contém 42 painéis brutos da V186 e 172 ainda sem atribuição. Os totais históricos reportados permanecem em 285 grupos e 56 painéis cotejados. [CI 49048256822](https://github.com/jbarumby/scicalc/actions/runs/49048256822) · [Auditoria](run-49048256822-audit.json) · [Ledger](panels-ci-ledger.json)
- A cabeça V97 foi autenticada pelo SHA-256 do ZIP e do membro `joint.json.gz`. A reconstrução em coordenadas novas combinou $B,D$ dos 248 painéis dos checkpoints esféricos com os seis blocos cilíndricos autenticados. A, B e C passaram no mesmo deslocamento físico. A inclusão direta deu os maiores pisos dirigidos de Schur nas duas paridades. A rota C passou também pela Cholesky intervalar do bloco de ordem 612 e pelo LDL do Schur residual de ordem 50. [Relatório matricial](SCHUR_CERTIFICATION.md) · [Certificado em coordenadas novas](alternate-certificate.json)

## Reprodução

Use Python 3.12, python-flint 0.9.0, NumPy 2.3.5 e SciPy 1.17.0. As duas últimas dependências são importadas pelas rotinas V87 reutilizadas. A auditoria preserva os hashes dos arquivos originais. Os argumentos que aceitam $R$ histórico recusam qualquer outro fator.

~~~sh
sha256sum -c NUMERIA_P93V186F/SHA256SUMS
python -m unittest discover -s NUMERIA_P93V186F -t . -v
python -O -m unittest discover -s NUMERIA_P93V186F -t . -v
python -m NUMERIA_P93V186F.analytic_omissions --out analytic.json
python -m NUMERIA_P93V186F.geometry_replay --prepared-zip v97-prepared.zip --out geometry.json
python -m NUMERIA_P93V186F.audit_run --archives actions-zips --output ci.json --ledger ledger.json
python -m NUMERIA_P93V186F.include_omissions --checkpoint-dir omitted-zips --out omission.json
python -m NUMERIA_P93V186F.compare_archived_panel --panel 167 --raw-panel panel-167.json.gz \
  --volume original-volume.zip --factor original-R.json.gz --out comparison.json
~~~

Os ZIPs `actions-zips/<artifact id>.zip` seguem o inventário `run-49048256822-pins.json`. Nomeie os ZIPs de `omitted-zips` como `v186d-panel-103.zip` a `v186d-panel-108.zip`. O modo `include_omissions` também aceita `--factor`, `--v182` e `--matrix-output`, que acrescentam os blocos nas coordenadas históricas quando o fator original é fornecido. A rota independente usa `alternate_replay` com `--v97-final`, `--v182`, os dois `--workers` e `--checkpoint-dir`. O parâmetro opcional `--witness-dir` exporta os fatores e soluções residuais em racionais exatos, com os hashes incluídos no recibo.

Os checkpoints esféricos aparecem com seus dois hashes no certificado. O código-fonte que os gerou está arquivado com o mesmo SHA-256 registrado pelos workers. `python -m NUMERIA_P93V186F.reproduce_spherical --help` lista a reprodução integral e a opção `--checkpoints-only`. Use `--jobs 2` e `--raw-mixed-out` para obter os mesmos blocos brutos. A quadratura esférica dos 248 painéis é necessária somente se os checkpoints originais precisarem ser recriados. [Fonte preservada](spherical-sweep-source.py) · [Certificado V186](../NUMERIA_P93V186/cumulative-D-reference.json)

A dimensão física permanece 662 por paridade. As condições de identidade do operador e de acoplamento exterior permanecem explícitas. [Schur e comparação de pisos](SCHUR_CERTIFICATION.md) · [Arquivos pendentes e hashes](BLOCKERS.md)
