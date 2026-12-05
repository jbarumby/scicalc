# NUMERIA–RIEMANN P93‑V.87

A V87 valida a localização direcional do déficit de 23 e identifica uma obstrução rigorosa na cabeça do minorante que usa a tabela grossa. Um refinamento de três blocos, com um débito de Schur separado para o conjunto excepcional, oferece uma alternativa com reserva exterior positiva e menor débito excepcional na cabeça.

## Resultados

| Resultado | Alcance |
| --- | --- |
| Cruzamento de 19 | Artefatos V84 autenticados e ponte de Schur recalculada exatamente. Pisos superiores a $2{,}31713\times10^{-91}$ no setor par e $4{,}69475\times10^{-87}$ no ímpar. O piso garantido para a janela finita supera $2{,}31713\times10^{-91}$. |
| Tabela V86 de 23 | 37.043 células listadas, 13.880.957 folhas omitidas e 3.381.742 subdivisões. O ZIP original e cada arquivo estão vinculados por SHA‑256. A localização reaproveita o certificado até 21 milhões. |
| Correção de fase | A redução inteira, a tabela de seno, os produtos e os somatórios são válidos para $1{,}567<a<1{,}568$, incluindo todas as frequências certificadas. |
| Localização global de posto três | $c\le1{,}948139$ nas duas paridades com 13/12 nos três blocos excepcionais. Também foram comparadas médias individuais e médias agrupadas. |
| Obstrução da cabeça grossa | A direção do bloco 68 tem quociente da cabeça suficiente abaixo de $-0{,}342$ nas duas paridades. O problema persiste na tabela grossa com fator 1 e persiste após refinar o bloco se o fator 13/12 for mantido. |
| Alternativa refinada | Três blocos refinados em $1/1024$. Com até 12 direções de momentos e sem a inflação anterior, $c<1{,}953573$ e a norma do débito **excepcional** da cabeça fica abaixo de $1{,}990393$. |

[Proveniência](PROVENANCE.md) · [Fase e inteiros](PHASE.md) · [Localização](LOCALIZATION.md) · [Demonstração direcional](DIRECTIONAL_PROOF.md) · [Base enriquecida e obstrução](ENRICHED.md) · [Alternativa refinada](REFINED.md)

Na configuração de posto três, a Gram após projetar os 3.675 modos é positiva nas duas paridades. O certificado dá recintos para a projeção de Legendre e cotas de acoplamento de baixa frequência, polo e borda. A configuração falha pela testemunha na cabeça suficiente. A alternativa de até 12 direções tem independência matemática e orçamento exterior, incluindo uma cota GL120 para vetores normalizados de suporte compacto. Restam a Gram intervalar quantitativa desse novo espaço, o débito ordinário e seus acoplamentos e os recintos matriciais finais. Os pilotos de 200 e 400 modos dependem dessas verificações.

O cruzamento certificado de 19 tem alcance na sua janela racional. O cruzamento de 23 ainda requer um piso dirigido da cabeça completa nas duas paridades e o verificador final. A Hipótese de Riemann global permanece em aberto.

## Reprodução

```bash
python -m pip install -r NUMERIA_P93V40/requirements.txt scipy==1.17.0
export OPENBLAS_NUM_THREADS=1
sha256sum -c NUMERIA_P93V87/SHA256SUMS
python -m unittest discover -s NUMERIA_P93V87 -t . -v
python -O -m unittest discover -s NUMERIA_P93V87 -t . -v
python -O -m NUMERIA_P93V87.provenance --verify NUMERIA_P93V87/evidence/provenance.json
python -O -m NUMERIA_P93V87.enriched --verify NUMERIA_P93V87/enriched.json
python -O -m NUMERIA_P93V87.refine --verify NUMERIA_P93V87/refine.json
python -O -m NUMERIA_P93V87.moment_budget --verify NUMERIA_P93V87/moment_budget.json
```

O workflow também restaura os dois arquivos espectrais já autenticados e reproduz a localização com os pesos inteiros arquivados. A varredura original permanece na V86. [Comandos completos do workflow](../.github/workflows/numeria-p93v87-directional-closure.yml)
