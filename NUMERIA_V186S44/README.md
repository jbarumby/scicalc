# NUMERIA–RIEMANN V186S44

A S44 certifica 160 modos de cabeça por paridade acoplados à cauda infinita de $Q_{1050}$. O corte de Legendre e a largura racional da S43 permanecem fixos. O espaço do piloto contém a cabeça e os modos a partir de 1050. Os demais índices ficam fora dessa certificação. [Base S43](https://github.com/jbarumby/scicalc/pull/132) · [Resultados exatos](RESULTS.json)

| Modos por paridade | Piso de Schur par | Piso de Schur ímpar |
| ---: | ---: | ---: |
| 64 | $2^{-228}$ | $2^{-218}$ |
| 80 | $2^{-260}$ | $2^{-253}$ |
| 96 | $2^{-289}$ | $2^{-276}$ |
| 112 | $2^{-309}$ | $2^{-300}$ |
| 128 | $2^{-327}$ | $2^{-316}$ |
| 144 | $2^{-341}$ | $2^{-332}$ |
| 160 | $2^{-354}$ | $2^{-340}$ |

## Compressão intermediária e acoplamento

A compressão $Q_{544}$ é coerciva, com pisos dirigidos de 0,00048158 no par e 0,0014015 no ímpar. A variante mais fina obtém 0,00056484 para $Q_{543}$ ímpar e fica inconclusiva para $Q_{543}$ par. A decomposição com quatro bandas dá reservas separadas para os acoplamentos entre a cabeça e a faixa intermediária. [Compressão](INTERMEDIATE_TAIL.md) · [Refinamento](TIGHT_TAIL.md) · [Pisos em quatro bandas](FOUR_BANDS.json)

O primeiro teste de mover a cauda do piloto a $J=544,550,600$ ficou inconclusivo em 16 modos nas duas paridades. Os testemunhos dirigidos mostram uma direção negativa do minorante de Schur escolhido e um quociente positivo do bloco de cabeça na mesma direção. O débito do acoplamento domina os restos de digama e do polo. Com oito bandas, o piloto de 16 modos com $Q_{600}$ certifica os pisos de Schur $2^{-85}$ no par e $2^{-80}$ no ímpar. Em 24 modos, o maior débito na direção de falha é o da banda de índices 600–649, nas duas paridades. A progressão parou nesse ponto. [Progressão de $Q_{600}$](MOVED_CUT_REFINED_PROGRESS.json) [Testes do acoplamento](MOVED_CUT.json)

A matriz inteira em $N=1050$ e a ponte física S30 continuam abertas. Os originais V97 foram autenticados. Os débitos GL24, GL144 regular e GL144 direcional coincidiram com as frações arquivadas. A próxima etapa usa a correção residual da resposta da cauda para preservar os sinais que o majorante atual perde. [Auditoria V97](V97_ARCHIVE_BINDING.json) · [Premissas pendentes](OPEN_PREMISES.md)

## Reprodução

Use Python 3.12 com `python-flint==0.9.0` e FLINT 3.6.0. O script verifica os manifestos, roda testes e certificados analíticos em Python normal e com `-O` e valida os pisos matriciais a partir dos mesmos parâmetros. A opção `--only-tests` executa apenas a parte leve. [Prova](PROOF.md) · [Suíte](tests.log)

```bash
python -m pip install python-flint==0.9.0
./reproduce.sh S37.zip S41.zip S42.zip S43.zip pasta-de-replay
```

Os ZIPs de entrada são os das etapas [S37](https://github.com/jbarumby/scicalc/blob/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/NUMERIA_V186S37.zip), [S41](https://github.com/jbarumby/scicalc/blob/b4a40e0668c76b93ca82349c0ff4ed1da9c7ed38/NUMERIA_V186S41/NUMERIA_V186S41.zip), [S42](https://github.com/jbarumby/scicalc/blob/ed13d6e84f6a7b6b3eddf932cd7bdd9d3c61893a/NUMERIA_V186S42/NUMERIA_V186S42.zip) e [S43](https://github.com/jbarumby/scicalc/blob/0a10582770ff4a0cafc4364d871c51969cff4974/NUMERIA_V186S43.zip). O pacote de prova contém o SHA-256 de cada checkpoint e os testemunhos diádicos. Os checkpoints completos, quando copiados juntos com suas arquivos SHA-256 para `pasta-de-replay/results`, permitem retomar sem montar as matrizes.

Os indicadores `L2_certified`, `L3_certified` e `RH_certified` permanecem falsos.
