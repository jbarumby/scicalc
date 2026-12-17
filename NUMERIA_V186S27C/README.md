# NUMERIA V186-S27C — Dados reais da extensão N1000

A V186-S27C autenticou e acumulou os 254 painéis discretos da extensão N750→N1000. O run correto da S26 é `49689103600`. A consolidação nova `50135794858` executou cinco lotes e uma fusão exata. Os quatro blocos finais NMRD1 são idênticos em Python normal e com `-O`. O ZIP dos dados e todos os seus membros também foram auditados localmente em ambos os modos. [Consolidação](https://github.com/jbarumby/scicalc/actions/runs/50135794858) · [Dados NMRD1](https://github.com/jbarumby/scicalc/actions/runs/50135794858/artifacts/17154072473) · [Resultados](RESULTS.json)

## Proveniência e cobertura

- A grade racional tem 349 painéis. A montagem discreta tem 250 da S26 e quatro pilotos S25, somando 36.576 nós e 128.524.000 recintos. A lista da omissão analítica tem 95 painéis. O recálculo independente GL144 reproduz 144 raízes e 288 momentos. Os débitos analíticos e o resto de quadratura para a forma final exigem vínculo separado.
- As 25 referências S20 e as 25 referências S24 do catálogo conferem com ID, tamanho e SHA-256 dos runs originais. Também foram recuperados e convertidos para NMRD1 os blocos brutos reais N675 e N750 do painel 110, com 34.350 e 114.300 recintos, respectivamente. Os checkpoints de transformação consolidados e as testemunhas dessas etapas são insumos distintos.
- A métrica real de ordem 400 foi certificada nas duas paridades a partir do artefato `J3600`, com pisos dirigidos superiores a 0,78636 e 0,78352. Os recintos de J400 e os hashes conferiram em ambos os modos. O cruzado métrico entre os primeiros 150 modos enriquecidos e os 250 seguintes foi incluído no controle.

## Schur e limites da certificação

A rotina em `schur.py` revalida o piso da cabeça de ordem 150 sobre os recintos atuais e testa o complemento de ordem 250 com resíduo dirigido. A redução opcional só entra se o teste de positividade também passar depois de subtrair o débito matricial inteiro. Os controles do algoritmo são sintéticos e foram executados separadamente da auditoria real dos blocos e da métrica. [Demonstração](PROOF.md) · [Logs](evidence)

A certificação do Schur real exige a montagem identificada de K400 e os testemunhos triangulares exatos. Os hashes de origem a recuperar estão no JSON. Os pacotes locais S20 e S24 contêm transformações e testemunhos que não constam nos seus runs de quadratura. O agregador anterior da S27 não foi localizado na árvore consultada. O agregador novo usa `arb(tuple(map(int, ...)))` para ler os diádicos.

## Reprodução

Execute a partir da raiz que contém `NUMERIA_V186S26` e `NUMERIA_V186S27C`.

```sh
python -m pip install python-flint==0.9.0
python -m unittest NUMERIA_V186S27C.test_certification
python -O -m unittest NUMERIA_V186S27C.test_certification
python -m NUMERIA_V186S27C.rule_audit
python -O -m NUMERIA_V186S27C.rule_audit
python -m NUMERIA_V186S27C.audit_consolidated NUMERIA_V186S27C_DADOS.zip \
  --sha256 56289bd84623e309b797778d49a8220098b3adcedbaae9fdbe2e794586989454 \
  --out auditada
```

Para refazer a consolidação integral via GitHub Actions, use o workflow `NUMERIA V186-S27C authenticate and sum real N1000 panels` na branch desta etapa. Cada lote verifica os originais publicados antes de ler seus membros. A fusão admite somente o conjunto completo dos 29 artefatos de painéis.
