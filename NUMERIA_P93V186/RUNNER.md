# Montagem com preparação compartilhada

O runner monta $B$ bruto e $D$ em painéis GL144 e grava um checkpoint por painel. A opção padrão avalia a representação cilíndrica de Bessel em todos os graus necessários. A recorrência histórica oferece uma segunda verificação dirigida para cada valor. O modo histórico executa a recorrência completa e confere quatro graus cilíndricos em quatro abscissas de cada painel. O campo backend registra o modo usado.

A preparação confere a Gram V97, os nós racionais e os recintos publicados de $J$. Ela é executada uma vez para todos os painéis faltantes da chamada. Os 384 átomos da fonte ficam acima de 5266, enquanto a quadratura termina em 4500. Em cada bloco, os momentos de ordem até 63 permitem reunir os recíprocos $1/(m\pm t+v)$ por Horner. Para $D=m-4500$ e $q=\max|v|/D<1$, o resto de cada soma é limitado por
$$
\frac{q^{64}}{D(1-q)}\sum_i |w_i t_i j_n(a t_i)|.
$$
A montagem confronta essas respostas com a soma direta sobre os átomos em quatro nós por painel. As matrizes usam $v=f-Ju$, o símbolo de doze termos e o coeficiente $\beta$ de cada banda. Os produtos Arb são calculados em blocos de 24 nós por padrão e conferidos por um segundo produto de painel inteiro. As medições distinguem esses custos do tempo de avaliação nodal e de gravação.

Quando os bytes originais do arquivo GL144 são fornecidos, seu SHA-256 e seus recintos são conferidos. Sem esse arquivo, o runner reconstrói as linhas e a malha V123 com as provas e hashes da V185G. O checkpoint guarda o contexto da regra, paridade, ordem de base, precisão, intervalo de frequência, coeficiente de banda e SHA-256. Os registros de desempenho são separados dos intervalos determinísticos.

    python -m NUMERIA_P93V186.run_batch --prepared /path/prepared --out /path/results --panels 144,145
    python -m NUMERIA_P93V186.run_batch --prepared /path/prepared --out /path/diagnostic --panels 144,145 --backend historical
    python -m unittest NUMERIA_P93V186.test_run_batch

Os checkpoints gerados guardam $B$ e $D$. O campo de $C$ está vazio até a aplicação de um fator histórico autenticado. O cotejo com os intervalos antigos exige dados adicionais. O cálculo de um painel estabelece seus recintos locais e não certifica a cabeça 650+12.

## Medições executadas

O painel **144**, intervalo $[1264,1280]$, foi montado com a representação cilíndrica completa, 144 nós GL, 187.200 avaliações cilíndricas nos nós e 38.784 avaliações de preparação da fonte. Todos os valores cilíndricos passaram a 1536 bits. As matrizes foram acumuladas a 768 bits. O escalonador aceitou o checkpoint com SHA-256 ab4687d0c35fd615fcbfc387e6e103f64151d524ed955a7509f92565a544cdd3. A preparação compartilhada levou 84,615 s e o painel levou 117,023 s, incluindo a escrita. A execução otimizada reabriu a matriz em 0,395 s, sem nova preparação nem avaliação nodal, com o mesmo checksum.

No diagnóstico com recorrência histórica, os painéis 144 e 145 levaram 3,044 s e 2,910 s após uma preparação única de 55,551 s. Nos quatro nós de teste de cada painel, as respostas por momentos levaram entre 0,0084 e 0,0086 s, e as somas diretas levaram entre 0,0468 e 0,0491 s. Como esse perfil usa a mesma avaliação esférica nas duas rotas, a medição isola aproximadamente o efeito da soma dos momentos. No painel cilíndrico, acumular em seis produtos levou 0,847 s. O produto inteiro com o mesmo desenho levou 0,627 s. Os produtos dirigidos concordaram em todas as entradas. O ganho de preparação e a contenção são fatos deste lote. O tamanho ótimo de bloco depende de memória e máquina.

Todas as 66.200 entradas dos blocos brutos $B/D$ do painel 144 na rota cilíndrica estão contidas nos recintos da execução histórica independente. Em 66.199 entradas, os dois pares de extremos diádicos coincidem. O teste compara as duas montagens locais. Os recintos originais de $C/D$ ficam para um cotejo posterior. O painel 145 tem somente o cálculo local diagnóstico de recorrência, conforme os indicadores do relatório. [Medições](runner-benchmark.json)
