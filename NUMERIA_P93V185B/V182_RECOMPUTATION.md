# V185-B — Recomposição independente do incremento e piso físico condicional

## Incremento real dos painéis 110 a 114

O replay reconstruiu os recintos dos 720 nós GL144 e os pesos positivos. Recalculou as 12 respostas de momento a partir dos 384 átomos e pesos racionais da V97. Os arquivos de Gram e nós passam pelos SHA-256 históricos. Os limites dos erros de interpolação são aplicados por resposta. A resposta nova é \(v=F^*k_t-JU_{600}^*k_t\), com \(J\) recalculado e comparado à geometria pública disponível. O símbolo usa a digama em Arb e o coeficiente beta exato da banda 1.

Os pisos calculados para a métrica independente ficaram acima de \(0{,}9669\) no setor par e \(0{,}9618\) no setor ímpar. Os dois blocos \(D=\sum_i w_i(s_i-\beta_1)v_i v_i^\mathsf{T}\) foram recalculados a 768 bits. Em cada paridade, as 2.500 entradas recalculadas ficaram contidas nos recintos publicados para o incremento. O erro analítico da regra permanece no orçamento histórico da V97. O replay desses cinco painéis deixa os outros 243 painéis montados e as 101 omissões sob suas evidências anteriores. [Recintos e contagens](d-increment-audit.json) · [Verificador](recompute_increment.py)

Recalculei também os blocos cruzados crus \(B\). O fator diádico regenerado a partir do ZIP oficial da V97 recertificou a cabeça de 612 dimensões nas duas paridades e reproduziu os seis pisos diádicos da publicação V108. Os coeficientes regenerados cabem exatamente na malha \(2^{-800}\) usada na V142. Conferi a multiplicação cruzada em Arb e também com produtos inteiros FLINT de centros e raios, aplicando arredondamento dirigido uma vez no fim. Com esse fator, as 61.200 entradas de \(R^\mathsf{T}B\) têm recintos sobrepostos aos do incremento V182. O SHA-256 do gzip regenerado diverge do publicado para o \(R\) da V182. A comparação permanece diagnóstica até autenticar os bytes originais ou um hash autenticado dos coeficientes diádicos. [Comparação de C](c-increment-diagnostic.json) · [Regeneração de R](v108-regeneration.json) · [Procedimento histórico](https://github.com/jbarumby/scicalc/blob/df99cff24814f9cbd4e78b494a2122d63595f0eb/NUMERIA_P93V112_ADAPTATIVA/REPRODUCE_BASELINE.md)

## Piso na métrica física

Se a cabeça física V97 verifica \(A_0\succeq\alpha I\) e \(A_R=R^\mathsf{T}A_0R\succeq\gamma I\), segue

\[
R^\mathsf{T}R\preceq A_R/\alpha,\qquad
A_R-hR^\mathsf{T}R-eI\succeq ((1-\theta)\gamma-e)I,\qquad h=\theta\alpha .
\]

A parte nova da métrica satisfaz \(G\preceq I\). Para o bloco \(D_0=D+(2-c_p-\ell_p)G\), basta verificar

\[
D_0-(h+e)I-\frac{C^\mathsf{T}C}{(1-\theta)\gamma-e}\succ0 .
\]

Os pisos \(\alpha\) e \(\gamma\) foram comparados com os recintos diádicos publicados na V108, cujo resumo vincula ao mesmo SHA-256 de \(R\) indicado pelo acumulado V182. Com \(\alpha\) arredondado para baixo na base física, \(\theta=12/25\) na paridade par e \(49/100\) na ímpar, obtive os seguintes resultados em Arb e pela rota de Gram inteira FLINT. A tabela dá \(h\) na métrica física e pisos inferiores para o Schur de dimensão 50. [Resumo histórico autenticado](v108-head-summary.json) · [Diádicos exatos](physical-audit.json)

| Paridade | Piso físico condicional \(h\) | Piso do Schur |
| --- | ---: | ---: |
| Par | \(3{,}696\times10^{-113}\) | \(>0{,}00395\) |
| Ímpar | \(1{,}1613\times10^{-108}\) | \(>0{,}000935\) |

O teste exige a identidade da cabeça, da geometria e do fator históricos e a validade das cotas de omissão, borda e beta. A propagação pela métrica física preserva a cobrança única desses débitos. A aritmética usa posições e pesos que o replay recalculou. O vínculo com os recintos arquivados de \(C\) e com toda a montagem anterior continua condicional. Os indicadores de certificação permanecem falsos.

## Checkpoints originais

O verificador admite os dois volumes somente por SHA-256, confere a lista dos 15 grupos, a simetria de \(D\), o escalonamento, os extremos e as métricas exatas por painel. Com ambos os volumes, compara a soma dos extremos e os bytes do gzip do incremento. Seis testes de controle passaram em Python normal e otimizado. O relatório dos dados recebidos identifica 15 registros de execução e zero checkpoints originais reproduzidos. [Estado dos volumes](checkpoints-status.json)

## Comandos

Use o checkout V97 f0be347e9bf33ce37e1e094308253d61df189557 no PYTHONPATH. O diretório apontado por PREP contém os dois arquivos V97 autenticados e FACTOR aponta para um fator local.

~~~bash
python -m NUMERIA_P93V185B.recompute_increment --archive "$ZIP" --prepared "$PREP" --out d-audit.json --raw-mixed-out raw-B.json.gz
python -m NUMERIA_P93V185B.compare_cross --archive "$ZIP" --raw-B raw-B.json.gz --factor "$FACTOR" --out c-audit.json
python -m NUMERIA_P93V185B.physical --zip "$ZIP" --head-summary NUMERIA_P93V185B/v108-head-summary.json
python -m NUMERIA_P93V185B.checkpoints "$ZIP" CHECKPOINTS_110_112.zip CHECKPOINTS_113_114.zip
~~~

A opção --candidate-factor é destinada ao cotejo diagnóstico e conserva o indicador de identidade desativado. Para diagnosticar apenas quais volumes faltam, passe ao último comando somente o ZIP principal. As matrizes e os pacotes recebidos ficam locais.

Os replays locais do incremento, da comparação cruzada e do Schur físico produziram JSONs idênticos em Python normal e com -O. O CI verifica os manifestos, as provas executáveis com dados públicos e os testes de controle. O replay integral dos cinco painéis usa os arquivos locais autenticados.
