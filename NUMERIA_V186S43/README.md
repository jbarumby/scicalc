# NUMERIA–RIEMANN V186S43

A S43 mantém o corte \(N=1050\) por paridade e a largura racional da S42. Reproduz os oito pisos publicados para 20–32 modos e certifica os pilotos de 40, 48 e 64 modos, cada um acoplado ao complemento infinito dos primeiros 1050 modos. Os pisos abaixo são de Schur. Os pisos da forma física completa no espaço de cada piloto constam no JSON. [Base S42](https://github.com/jbarumby/scicalc/pull/131) · [Resultados](RESULTS.json)

| Modos por paridade | Schur par | Schur ímpar |
| ---: | ---: | ---: |
| 20 | \(2^{-101}\) | \(2^{-96}\) |
| 24 | \(2^{-116}\) | \(2^{-111}\) |
| 28 | \(2^{-133}\) | \(2^{-125}\) |
| 32 | \(2^{-148}\) | \(2^{-138}\) |
| 40 | \(2^{-170}\) | \(2^{-161}\) |
| 48 | \(2^{-193}\) | \(2^{-182}\) |
| 64 | \(2^{-228}\) | \(2^{-218}\) |

Em 64 modos, os pisos da forma física no espaço do piloto são pelo menos \(1{,}9274\times10^{-70}\) no setor par e \(1{,}9572\times10^{-67}\) no ímpar. A primeira fatoração falhou no prefixo 53 em ambos os setores. Recintos mais estreitos para as primitivas Legendre permitiram fechar a fatoração recursiva com os pesos originais. [Diagnóstico inicial](INITIAL_64_DIAGNOSTIC.json)

## Resultados estruturais

- O defeito de compressão de \(t^{-4}\) é positivo de posto um por paridade. As normas são aproximadamente \(1{,}9432140\times10^{-14}\) e \(1{,}9395162\times10^{-14}\). Para \(2\le r\le N\), o defeito de \(t^{-2r}\) tem posto \(r-1\) e, para \(r\ge3\), é indefinido. O coeficiente de \(t^{-4}\) na expansão da digama é negativo. [Prova do defeito](DEFECT_PROOF.md) · [Recintos](RANK_ONE_DEFECT.json)
- O comutador das translações físicas com Casimir tem termo de fronteira de posto dois em cada paridade e um termo interior de posto infinito. A estrutura deixa calcular o Gram por integrações polinomiais locais mantendo a soma assinada. Os controles incluem coeficientes de Gaunt, regras de paridade, símbolos \(3j\) e \(6j\) e reacoplamento. [Prova aritmética](ARITHMETIC_PROOF.md) · [Acoplamento](ANGULAR_COUPLING.json) · [Deslocamento](ARITHMETIC_DISPLACEMENT.json)
- O piso de cauda na banda intermediária aumenta em mais de 0,30131. O majorante da inversa conserva os pisos das outras duas bandas e reduz o débito de Schur em ordem de Löwner com um ganho estritamente positivo dirigido em uma coordenada. A montagem compartilha momentos arquimedianos e usa integração polinomial exata por partes no Gram de translações. [Prova do piloto](PROOF.md) · [Replay S42](GATE.json) · [Recintos da expansão](BLOCK_SCHUR.json)
- A auditoria histórica certifica pisos da métrica enriquecida no corte 1050 maiores que 0,79904008 e 0,79744865. Os hashes e recintos autenticam a geometria. A identidade do operador da S30 segue pendente, e \(K400\) permanece o minorante de Schur histórico. [Prova histórica](HISTORICAL_PROOF.md) · [Cotas e hashes](HISTORICAL_BRIDGE.json)

## Direções críticas

Em 32 modos, as três contribuições da cabeça física se cancelam em quocientes de aproximadamente \(6{,}005\times10^{-45}\) e \(5{,}714\times10^{-42}\) nos vetores diádicos escolhidos. O débito de Schur responde por cerca de 1,83% e 1,74% respectivamente nesses vetores. Na metade central do intervalo os vetores têm mais de 99,99% da massa. A congruência verificada fornece uma matriz bem condicionada na métrica transformada. Os quocientes ínfimos na métrica física ortonormal persistem e certificam a existência de direções com forte cancelamento. [Vetores e quocientes](CRITICAL_DIRECTIONS.json)

## Desempenho observado

No mesmo processo, para as 256 entradas da cabeça par de 16 modos em 768 bits, as integrais individuais S42 levaram 10,18 s e a montagem com os momentos compartilhados levou 1,63 s. O raio máximo cresceu de aproximadamente \(6{,}66\times10^{-209}\) para \(9{,}25\times10^{-202}\), e os 256 recintos se sobrepuseram. A expansão refinada inteira foi executada em aproximadamente 184 s. [Medições](head-benchmark.log) · [Log da expansão](expansion-refined.log)

## Reprodução

Use Python 3.12 e `python-flint==0.9.0` (FLINT 3.6.0). O script autentica os sete ZIPs externos pelo SHA-256, verifica os manifestos históricos e da S43, executa testes em Python normal e com `-O` e reproduz os certificados em Arb. Os ZIPs grandes são dependências externas para reutilização. Os hashes exatos estão em `bridge_audit.py` e no [ledger histórico](HISTORICAL_BRIDGE.json).

```bash
python -m pip install python-flint==0.9.0
./reproduce.sh NUMERIA_V186S27C.zip NUMERIA_V186S32_REPLAY_FULL.zip \
  NUMERIA_V186S37.zip NUMERIA_V186S38.zip NUMERIA_V186S41.zip \
  NUMERIA_V186S42.zip J3600.zip
```

O último argumento opcional é um diretório para os arquivos de replay. A reprodução local usou 768 bits para a S42 e 1536 bits para a expansão, com precisão interna dirigida e adaptativa para a recorrência de Legendre. Os cortes e as normalizações permanecem fixos. Os números de progresso e desempenho estão nos logs. Os resultados exatos estão em `RESULTS.json` e nos certificados que ele vincula.

Os ZIPs Git autenticados do replay físico estão disponíveis na [S37](https://github.com/jbarumby/scicalc/blob/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/NUMERIA_V186S37.zip), na [S38](https://github.com/jbarumby/scicalc/blob/9fcfac7c97aa2b659f165d6b7949a30505eac5ca/NUMERIA_V186S38/NUMERIA_V186S38.zip), na [S41](https://github.com/jbarumby/scicalc/blob/b4a40e0668c76b93ca82349c0ff4ed1da9c7ed38/NUMERIA_V186S41/NUMERIA_V186S41.zip) e na [S42](https://github.com/jbarumby/scicalc/blob/ed13d6e84f6a7b6b3eddf932cd7bdd9d3c61893a/NUMERIA_V186S42/NUMERIA_V186S42.zip). A auditoria histórica usa também os pacotes originais S27C e S32 e o [artefato J3600](https://github.com/jbarumby/scicalc/actions/runs/49655951573/artifacts/16934648325). O [inventário das premissas](OPEN_PREMISES.md) identifica as dependências da ponte S30 e a extensão da certificação. `L2_certified`, `L3_certified` e `RH_certified` permanecem falsos.
