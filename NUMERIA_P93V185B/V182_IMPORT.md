# V185-B — Replay do ZIP principal V182

O ZIP recebido tem 24.041.102 bytes e SHA-256 **a1014e7a55be84050e3ebe2519d4bc2a64d13beb729f04ad078f65624553a1c3**. O verificador conferiu o manifesto inteiro, os três hashes publicados dos produtos, as dimensões \(612\times50\) e \(50\times50\) em cada paridade e as métricas inteiras da soma e do incremento. Também conferiu 40 referências do ledger a ledgers anteriores e os vínculos dos 15 registros de grupo. A partição é de 248 painéis montados, 95 omissões analíticas condicionais e seis localizadas condicionais. [Dados da execução](v182-audit.json)

## Recuperação V181 e um elo original

Para cada extremo, a diferença entre o total e o incremento dos painéis 110 a 114 dá um candidato a extremo do acumulado anterior. A diferença entre extremos do mesmo lado inverte a soma arquivística. A identidade dos bytes anteriores foi estabelecida pela comparação com o SHA-256 publicado. Os recintos recuperados foram reabertos e conferidos.

O arquivo recuperado tem 12.482.055 bytes e SHA-256 **c7366c8b9c6faab710cdf55b26ff974e02e4b71b8a40778d07a08d6e15418a71**. A soma direta do V181 confirmado pelo hash e do incremento V182 autenticado reproduziu o gzip V182 byte a byte. São 66.200 entradas e 132.400 extremos exatos. Este replay cobre um elo entre acumulados.

## Schur condicional nos blocos recebidos

Seja \(\gamma=999999/1000000\) o piso do bloco superior precondicionado, conforme o relatório que descreve o replay V122. Com \(h\) o deslocamento e \(e=10^{-8}+10^{-11}+10^{-214}\) para omissões, borda e beta, a cota inferior para o Schur é

\[
D+(2-c_p-\ell_p)G-(h+e)I-\frac{C^\mathsf TC}{\gamma-h-e}.
\]

A validade exige a mesma cabeça, o mesmo \(R\) exato e a métrica \(G=I-JJ^\mathsf{T}\) na base histórica, além das premissas dos orçamentos. O bloco superior mantém sua perda escalar histórica. Os débitos GL históricos entram uma única vez em cada parcela pertinente.

Calculei \(C^\mathsf TC\) de duas formas. A primeira multiplica recintos em Arb a 768 bits. A segunda usa matrizes inteiras FLINT para calcular o centro e a majorante dos raios. Para centros dobrados \(X\) e larguras \(W\) na malha \(S=2^{768}\), o numerador central é \(X^\mathsf TX\) e o erro é limitado por \(|X|^\mathsf TW+W^\mathsf T|X|+W^\mathsf TW\), com denominador \(4S^2\). Os 2.500 recintos de Gram por paridade se sobrepuseram e ambas as rotas deram pisos Cholesky estritamente positivos. A tabela apresenta pisos do **Schur de dimensão 50**, arredondados para baixo. [Código](replay_v182.py) · [Diádicos exatos](v182-audit.json)

| Deslocamento precondicionado | Par | Ímpar |
| --- | ---: | ---: |
| \(23/8192\) | 0,00971760 | 0,00972368 |
| \(47/16384\) | 0,00970720 | 0,00971329 |

Os originais de \(R\), da prova superior V122 e do vínculo à geometria V116 seguem pendentes. Os indicadores de certificação continuam falsos. As outras 39 adições, o ledger V181 e os 15 arquivos de grupo seguem fora do pacote principal. Os dois volumes para refazer o incremento são **NUMERIA_P93V182_CHECKPOINTS_110_112.zip** e **NUMERIA_P93V182_CHECKPOINTS_113_114.zip**. Seus hashes constam em **checkpoint-archives.json**.

## Reprodução

~~~bash
python -m NUMERIA_P93V185B.replay_v182 --zip NUMERIA_P93V182_MONTAGEM_DISCRETA_COMPLETA.zip --output v182-audit.json --write-recovered-v181 v181-sum-CD.json.gz
python -O -m NUMERIA_P93V185B.replay_v182 --zip NUMERIA_P93V182_MONTAGEM_DISCRETA_COMPLETA.zip --output v182-audit-O.json
cmp v182-audit.json v182-audit-O.json
~~~

Os dois JSONs produziram SHA-256 **15cbca25ed59ef99f2c2f920bf96a60974f1d617c4b0ca1adda685c5b54bfb15**. Os oito testes em cada modo passaram. O ZIP recebido e o gzip recuperado permaneceram fora do GitHub.
