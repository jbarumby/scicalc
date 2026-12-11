# NUMERIA P93–V183 — Auditoria da montagem e do piso finito

A V183 parte de `dd3f7cc6246277875b19bb3e1c4fb8101f888a58`, a V182 publicada na branch `numeria-p93v127-panel0-evidence`. A auditoria verificou os SHA-256 dos arquivos publicados e os 39 elos declarados de soma/ledger de V143 até V182. Reconstituiu a partição de 349 painéis dos relatórios e reexecutou a recuperação de $\beta$ em Arb a 768 bits. Os sete coeficientes são iguais às frações arquivadas. A ponte condicional em norma fica abaixo de $10^{-214}$. A cota analítica dos 95 painéis omitidos ficou abaixo de $2\times10^{-29}$, sob as premissas de operador explicitadas. [Proveniência](HISTORICAL_PROVENANCE.md) · [Demonstração](PROOF.md)

Para os recintos publicados de $J$, certifiquei $G>0{,}9669I$ na paridade par e $G>0{,}9618I$ na ímpar. O replay da Gram V97 confirmou 78 contenções de Cholesky por paridade. As duas perdas escalares da cabeça V97 foram extraídas do artefato autenticado. A fórmula da borda oferece um débito adicional em norma inferior a $10^{-11}$, condicionado à mesma geometria e a $\|R\|\le10^{57}$ no fator efetivamente usado. [Métrica e parcelas não quadraturais](NONQUADRATURE.md) · [Cotejo da Gram](gram-crosscheck.json)

A soma cumulativa C/D, a comparação real com a V118 e o piso de Schur continuam pendentes. O arquivo mais urgente é `NUMERIA_P93V182_MONTAGEM_DISCRETA_COMPLETA.zip`, seguido dos dois volumes de checkpoint, da candidata V118 e das entradas exatas de V122. O inventário separa hashes publicados de bytes efetivamente autenticados. As duas paridades aguardam essas matrizes; os indicadores de certificação permanecem falsos. [Inventário](external.json) · [Ledger](audit.json) · [Resultados reproduzidos](replay.json)

## Reprodução

Python 3.12 e `python-flint==0.9.0`. Para reproduzir os coeficientes a partir das rotinas históricas em vez de apenas verificar a cópia pública, use um checkout separado do commit V97 `f0be347e9bf33ce37e1e094308253d61df189557` no `PYTHONPATH`.

```bash
python -m pip install 'python-flint==0.9.0' 'numpy==2.3.5' 'scipy==1.17.0'
sha256sum -c NUMERIA_P93V183/SHA256SUMS
sha256sum -c NUMERIA_P93V183/SOURCE_SHA256SUMS

out=$(mktemp -d)
python -m unittest discover -s NUMERIA_P93V183 -p 'test_*.py' -v
python -O -m unittest discover -s NUMERIA_P93V183 -p 'test_*.py' -v
python -m NUMERIA_P93V183.audit --output "$out/audit.json"
python -O -m NUMERIA_P93V183.audit --output "$out/audit-O.json"
cmp NUMERIA_P93V183/audit.json "$out/audit.json"
cmp "$out/audit.json" "$out/audit-O.json"
PYTHONPATH=/caminho/checkout-v97 python -m NUMERIA_P93V183.replay \
  --historical-v97 --output "$out/replay.json"
cmp NUMERIA_P93V183/replay.json "$out/replay.json"
```

Para receber os originais, passe `--archive-dir /caminho/evidencias` ao módulo `audit`. Os ZIPs verificados permanecem intactos. Para o replay de adição, preserve os três arquivos brutos, verifique suas identidades no inventário e converta sem arredondamento cada matriz para o formato de `consolidate.read_receipt`. Cada documento contém `lattice_bits=768`, `coordinates="diag(R,I)"`, a lista ordenada `panels`, `context_sha256` que vincula fontes, regra e transformação, e os blocos `blocks.even.C`, `blocks.even.D`, `blocks.odd.C`, `blocks.odd.D` com pares de inteiros. Forneça ao módulo `consolidate` cada caminho e SHA-256 de recibo normalizado usando `--prior`, `--increment`, `--total` e, opcionalmente, `--candidate`. O replay usa adição inteira FLINT. O resultado de soma relativo a recibos precisa do vínculo auditado a cada original antes de ser usado na certificação.

Depois disso, a prioridade é ligar os mesmos $R,J$ e a mesma cabeça aos quatro blocos cumulativos, fechar a contabilidade das parcelas finais e rodar o complemento de Schur para $\tau=23/8192$ em ambas as paridades. O piso intermediário $\tau'=47/16384$ pode ser usado apenas após validar a respectiva referência. Uma certificação de dimensão finita tem o escopo dessa compressão.


A verificação opcional da Gram usa o membro refined-gram.json do artefato V97 16018465470.
Passe seu caminho a python -m NUMERIA_P93V183.archive_gram --refined-gram … --output ….
O resultado local coincide byte a byte em Python normal e otimizado.


O replay offline da perda escalar verifica o ZIP V97 e o vínculo entre seus cinco membros.
Execute `python -m NUMERIA_P93V183.prepared_loss --zip /caminho/prepared.zip --verify NUMERIA_P93V183/v97-prepared-loss.json`.
