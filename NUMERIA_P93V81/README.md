# NUMERIA–RIEMANN P93-V.81

A V.81 reconstrói os orçamentos analíticos do minorante na janela de 19, com corte de 3.450 modos por paridade, $T=4500$, $\Omega=50\,000\,000$ e a meia-largura racional da V.79. Os resultados abaixo precedem qualquer montagem integral. [Orçamento exato](analytic.json) · [Demonstração](PROOF.md)

| Verificação | Resultado |
| --- | ---: |
| V.80 e arquivo ZIP original | SHA‑256 conferido, largura e manifesto vinculados |
| Células positivas da V.80 | 21.624 reproduzidas, com o mínimo diádico original |
| Cobertura das lacunas | 3.907.341 intervalos pelo replay Arb autenticado da V.80 |
| Erro GL120 por entrada acumulado | $<7{,}661\times10^{-102}$ |
| Erro GL120 em norma no corte 3.450 | $<2{,}643\times10^{-98}$ |
| Cota V.80 para localização | $c\approx1{,}8452760759$ |
| Cota assinada com Young uniforme 32 | $c<1{,}77$ |
| Cota adotada com Young adaptativo | $c=71/40=1{,}775$ |
| Piso do complemento infinito | $\mu>0{,}224999999999$ |
| Norma de eliminação da cauda | $\tau<2{,}646\times10^{-20}$ |

O esquema escolhido usa o fator de Young 2 em 2.810 dos 2.862 blocos. O replay independente dos dois setores dá uma cota comum de aproximadamente 1,7746597854, arredondada para $71/40$ na montagem. Cada multiplicador do débito da cabeça é menor ou igual a 32. Como os Gram dos blocos são positivos, isso reduz o débito da cabeça em ordem de Loewner em relação à alternativa V.80 uniforme 32. A reserva da cauda aumenta de cerca de 0,154724 para 0,225. [Recintos e pesos assinados](evidence/signed-localization.json.gz) · [Alternativa V.80](evidence/v80/provenance.json)

O testemunho dirigido de um bloco dá quocientes maiores que 1,70745 e 1,70731 nos setores par e ímpar. Ele exclui uma cota $c\le1{,}7$ para a norma do multiplicador positivo não comprimido da tabela atual. Uma cota após compressão aos modos acima de 600, ou uma tabela diferente, exigiria outro argumento. [Testemunho](evidence/signed-localization-witness.json)

## Pilotos certificados na largura de 19

Os dois prefixos passaram em Arb a 512 bits, usando a cabeça corrigida do esquema adaptativo e a quadratura GL120 da V.81. A montagem local dos blocos de 400 modos levou 678,066 s.

| Modos por paridade | Piso inferior par | Piso inferior ímpar |
| ---: | ---: | ---: |
| 200 | $2{,}7155261\times10^{-91}$ | $5{,}3179974\times10^{-87}$ |
| 400 | $2{,}4568465\times10^{-91}$ | $4{,}9232686\times10^{-87}$ |

O relatório local registra os pisos diádicos e os hashes das duas matrizes. Essa execução propôs e verificou diretamente os pesos inteiros. O GitHub Actions reproduziu exatamente os quatro pisos e os dois hashes de matriz com o plano publicado. Os ZIPs das duas evidências e o conteúdo do checkpoint foram verificados por SHA‑256. A chave `data_sha256` na proveniência é o digest do conteúdo intervalar descomprimido usado na retomada. [Resultado local](evidence/pilot-local.json) · [Resultado no Actions](evidence/pilot-actions.json) · [Proveniência](evidence/pilot-actions-provenance.json) · [Checkpoint](https://github.com/jbarumby/scicalc/actions/runs/47205654746/artifacts/15776138109)

## Reprodução

Execute da raiz do repositório. O modo rápido valida todos os arquivos da V.80, reproduz as 21.624 células positivas e usa as lacunas certificadas no run original. A opção `audit --full-spectrum --out replay.json` refaz também as lacunas em Arb. [Run V.80](https://github.com/jbarumby/scicalc/actions/runs/47010400833)

```bash
python -m pip install -r NUMERIA_P93V40/requirements.txt scipy==1.17.0
export OPENBLAS_NUM_THREADS=1
sha256sum -c NUMERIA_P93V81/SHA256SUMS
python -m unittest discover -s NUMERIA_P93V81 -t . -v
python -O -m unittest discover -s NUMERIA_P93V81 -t . -v
python -O -m NUMERIA_P93V81.audit --verify NUMERIA_P93V81/analytic.json
python -O -m NUMERIA_P93V81.listed --verify NUMERIA_P93V81/listed.json
python -O -m NUMERIA_P93V81.panel_report --verify NUMERIA_P93V81/quadrature-panels.json
python -O -m NUMERIA_P93V81.pilot_evidence
```

Os pilotos avaliam 200 e 400 modos no mesmo cálculo. O checkpoint guarda os recintos Arb, com SHA‑256 do conteúdo, largura, ordem, corte e hash das fontes da montagem. Uma execução separada em 200 pode ser retomada em 400 com `--resume` e `--resume-sha256` fornecido por uma origem autenticada. Um teste inconclusivo preserva a saída e devolve código 2. A opção `--scheme 2` usa o orçamento histórico da V.80.

A montagem atual se limita aos dois pilotos, ambos dentro dos primeiros 600 modos. Uma continuação acima de 600 deve restringir a Gram localizada ao bloco inicial, zerar seus cruzamentos com os demais índices e aplicar o débito escalar $c$ na diagonal complementar antes de certificar novos prefixos.

```bash
mkdir -p results checkpoints
python -u -O -m NUMERIA_P93V81.pilot --target 400 \
  --out results/pilots.json --checkpoints checkpoints
```

O cruzamento de 19 exige certificar a cabeça completa no novo modelo nas duas paridades e executar o verificador final. A Hipótese de Riemann global permanece em aberto.
