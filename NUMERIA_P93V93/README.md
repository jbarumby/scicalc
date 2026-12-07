# NUMERIA P93-V.93 — dependência intervalar

Esta etapa audita evidências arquivadas V90/V91 e faz pós-processamento exato; não recalcula a montagem da cabeça. Os resultados separam medições exatas, constatações documentais e questões causais em aberto.

## Execução

```bash
python -m NUMERIA_P93V93.audit_interval_dependency \
  --v90-dir /caminho/v90-signed-joint-schur \
  --v91-dir /caminho/v91-precision-joint \
  --output NUMERIA_P93V93/results/interval-dependency.json
python -m unittest NUMERIA_P93V93.test_interval_dependency
python -O -m unittest NUMERIA_P93V93.test_interval_dependency
```

O auditor valida os manifests SHA-256 de entrada, esquemas, hashes de ligação, dimensões, rank, largura, alinhamento dos Grams e reindexamento. Endpoints são tratados como frações dyádicas exatas. A compatibilidade ordinária é testada sem erro GL e depois com expansão simétrica por entrada pela cota uniforme arquivada. A semântica e o valor da cota são verificados com Arb contra a fórmula GL nos bits arquivados. O comparativo cobre 2.592 posições (duas paridades × 36 × 36).

## Resultados centrais

- O maior raio do bloco final 12×12 cresce por fatores aproximados de `4.82×10^12` em ambas as paridades; os dyádicos, somas de quadrados e majorantes Frobenius exatos estão em `results/interval-dependency.json`.
- Das 2.592 posições ordinárias na subbase comum, 1.440 sobrepõem antes de contabilizar a cota GL; 2.592 sobrepõem depois da expansão por entrada. Isso não certifica a cabeça nem outras parcelas.
- A origem causal do alargamento no bloco de momentos continua **não identificada**: os artefatos históricos não segregam as nove fontes pedidas.

## Observação de precisão

A auditoria final reproduzível usa no máximo 768 bits. Na depuração inicial houve uma checagem **escalar** da cota GL a 1.536 bits, acima do teto; o resultado foi descartado e não foi usado em matrizes ou conclusões. A cota foi reavaliada para os resultados finais em 512/768 bits. O JSON registra essa ocorrência explicitamente.

Ver também [`COMPONENT_AUDIT.md`](COMPONENT_AUDIT.md). Campos ausentes nos artefatos significam “não isolável”, não zero. Decimais no relatório são aproximações de leitura; o JSON conserva os valores dyádicos/frações exatos.
