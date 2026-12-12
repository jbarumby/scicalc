# NUMERIA P93–V186 — Replay automatizado

A V186 parte de **fff43054783cadbe2b45eeb1b97caea8d4568a3a**, ponta publicada da V185-M. O CI V185-M terminou com cinco artefatos B/D para 139–143. A auditoria autenticou os cinco ZIPs, os hashes internos de checkpoints e os 331.000 recintos brutos. Esses painéis aguardam cotejo com o C/D original e ficam fora do plano de novas avaliações. [CI V185-M](https://github.com/jbarumby/scicalc/actions/runs/49022361997) · [Auditoria dos artefatos](v185m-byte-audit.json)

O [ledger de painéis](panels.json) separa os 29 cotejos herdados, os cinco resultados B/D da V185-M e os 214 painéis inicialmente elegíveis. Os 11 painéis iniciais V142 formam lotes próprios. O [índice de grupos](historical-groups.json) cobre 711 grupos em 89 volumes. Os 150 replays anteriores ficam registrados como resultados históricos reportados. Os 561 restantes dependem dos volumes originais.

O runner utiliza a mesma preparação da base para todos os painéis faltantes no lote, com momentos de recíprocos e matrizes Arb em bloco. A regra GL144 é reconstruída com a vinculação canônica da V185-G. O modo cilíndrico produz cotas dirigidas e verifica cada grau avaliado por uma segunda recorrência. As execuções local e remota acrescentaram os painéis 144 e 145, respectivamente. O ledger do lote remoto coincide com o consolidado e com o recálculo local das verificações de admissão. Restam 212 painéis elegíveis para a avaliação cilíndrica. [CI V186](https://github.com/jbarumby/scicalc/actions/runs/49024113301) · [Ledger consolidado](first-ci-ledger.json) · [Runner](RUNNER.md) · [Prova e escopo](PROOF.md)

## Planejar e retomar

~~~bash
python -m NUMERIA_P93V186.scheduler plan --out plano.json
python -m NUMERIA_P93V186.run_batch --prepared prepared --out checkpoints --panels 144,145
python -m NUMERIA_P93V186.scheduler collect --checkpoints checkpoints --out ledger.json
python -m NUMERIA_P93V186.scheduler plan --previous ledger.json --out restantes.json
~~~

Use um checkout V97 autenticado no PYTHONPATH ao montar painéis. O valor de prepared aponta para os dois membros verificados do artefato oficial V97. Um checkpoint completo é formado por panel-NNN.json.gz e seu SHA-256. Uma execução retomada no mesmo diretório pula os checkpoints completos com contexto idêntico. Um conflito de hashes ou de método interrompe o passo correspondente.

O push executa um painel de teste conforme a política versionada. Com `limit_batches=0` na política ou no despacho, uma única execução agenda todos os lotes elegíveis, com quatro jobs em paralelo. A esteira autentica artefatos oficiais via SHA-256, restaura checkpoints de tentativas anteriores, publica um ledger em cada lote e consolida a cobertura da execução com o plano restante. Os arquivos compactos carregam o estado validado. Os recintos B/D dos lotes permanecem nos artefatos de origem. [Política do push](ci-batch-policy.json)

A comparação remota com C exige acesso autorizado aos bytes de R e aos grupos ou acumulados históricos. Os indicadores de fechamento, cruzamento e RH permanecem desativados. [Auditoria](AUDIT.md) · [Desempenho](PERFORMANCE.md) · [Insumos pendentes](BLOCKERS.md)
