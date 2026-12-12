# V186 — Desempenho medido

## Produto dirigido em malha inteira

No caso de controle \(192\times96\) por \(192\times32\), com malhas \(2^{-800}\) e \(2^{-768}\), a soma dirigida elemento a elemento em Python levou 0,627 s. A formulação em blocos FLINT levou 0,103 s no mesmo processo. Os 3.072 recintos tiveram extremos e larguras idênticos, com pico do processo de 40.624 KiB. O ganho de 6,08 vezes mede esse teste sintético de produtos inteiros. [Medição bruta](benchmark-exact.json)

## Preparação e momentos compartilhados

A V185-M preparava separadamente cada job de painel, com 38.784 avaliações cilíndricas na origem e 187.200 por painel. Um lote com cinco painéis pode reduzir de 1.129.920 para 974.784 a quantidade de avaliações cilíndricas nesse modelo, mantendo as 720 abscissas e os mesmos graus. A diferença de 155.136 corresponde a quatro preparações eliminadas. A medição de tempo depende também da distribuição de precisão e do custo de I/O.

Em um diagnóstico local com recorrência esférica completa e verificações cilíndricas pontuais, os painéis 144 e 145 custaram 55,55 s de preparação compartilhada e 3,04/2,91 s de montagem. A aproximação por 64 momentos foi avaliada com resto de série dirigido. Nos quatro nós de controle por painel as respostas intermediárias foram verificadas pela soma direta dos átomos. Nesse diagnóstico o produto Arb do painel inteiro foi mais rápido que os blocos de 24, embora ambos produzam recintos compatíveis. Os checkpoints de cerca de 7,08 MB por painel foram separados dos checkpoints da execução cilíndrica.

A ordem de cálculo pode alterar larguras de intervalos por dependência e arredondamento. As diferenças observadas entre recintos de C só podem ser atribuídas a esses mecanismos em entradas cuja identidade matemática e fator original tenham sido confirmados. Para a avaliação cilíndrica a V186 reduz mudanças repetidas de precisão e reutiliza o prefator por argumento, com cotas de largura em cada grau. A comparação do desempenho do FLINT nativo de Bessel por sequências completas segue aberta. A etapa de matrizes utiliza o FLINT nativo via python-flint e o GMP pela aritmética inteira do FLINT.

## Painel 144 com avaliação cilíndrica completa

As 187.200 avaliações nos 144 nós e 38.784 avaliações nas abscissas da base fecharam a 1.536 bits internos. A montagem matricial foi a 768 bits e levou 201,66 s no total, incluindo 84,62 s de preparação e um checkpoint de 7.080.650 bytes. A retomada com `python -O` levou 0,395 s, com zero novos nós e SHA-256 idêntico. Os 66.200 recintos B/D ficaram contidos nos da execução esférica do mesmo painel e 66.199 pares de extremos coincidiram exatamente. O produto Arb em blocos levou 0,847 s e o produto inteiro levou 0,627 s. A medição pontual da soma dos átomos com preparação esférica isolou o custo dos momentos, cerca de 0,0085 s perante 0,047 a 0,049 s da soma direta. [Registros das medições](runner-benchmark.json)

O painel 145, montado no GitHub Actions com a mesma precisão, levou 327,58 s, incluindo 134,47 s de preparação. O checkpoint teve 7.080.231 bytes. Nesse painel o produto Arb inteiro também foi mais rápido, com 0,786 s ante 1,334 s em blocos. Entre as duas rotas do painel 145 todos os 66.200 intervalos se sobrepuseram e 66.188 apresentaram inclusão do cilíndrico no esférico. O consumo máximo de memória da montagem cilíndrica completa não foi medido. [Recibo CI](first-ci-evidence.json) · [Extremos exatos](panel145-route-comparison.json)
