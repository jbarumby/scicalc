# V185-E — escopo da prova local

Se H é simétrica e encerrada pelos intervalos históricos, escreva H=H0+E, com H0 simétrica diádica e ||E||2 <= máxima soma de raios por linha. O R original é triangular não singular, representável exatamente na malha 2^-800. Logo ||R^T E R||2 <= ||E||2 ||R||F². Gershgorin de R^T H0 R, calculado em GMP, menos a cota acima fornece um minorante para R^T H R. Não há erro de arredondamento de R nem uma nova cobrança GL. O minorante supera 999999/1000000 nas duas paridades. Esta prova é da cabeça arquivada, não de uma identificação analítica global.

Para x>0, a função esférica de Bessel admite a expressão finita
j_n(x) = Re[(-i)^(n+1) exp(ix) sum_{k=0}^n i^k (n+k)!/(k!(n-k)!(2x)^k)]/x.
Ela independe da recorrência de ordem histórica. Pela representação integral j_n(x)=i^(-n)/2 integral_{-1}^1 exp(ixt) P_n(t) dt e |P_n(t)|<=1, |j_n'(x)|<=1/2. Portanto o recinto num ponto médio pode ser estendido ao intervalo de argumentos com metade de seu raio. A execução local usou inteiros dirigidos a 8192 bits e MPFR para seno/cosseno, em 14 nós e oito graus, verificando 112 contenções. Não é uma prova de todos os integrandos enriquecidos.

Para o Schur físico, H>=alpha I implica R^T R<=R^T H R/alpha. Se R^T H R>=gamma I, h=theta alpha e e=10^-8+10^-11+10^-214, a cabeça deslocada é minorada por ((1-theta)gamma-e)I. Para o bloco novo, G<=I e o complemento de Schur inferior é D+(2-cap-loss)G-(h+e)I-C^T C/((1-theta)gamma-e). Os testemunhos locais reproduzem positividade condicional nos dois setores. A validade dos recintos de toda a quadratura enriquecida e a vinculação das cotas analíticas continuam pré-requisitos. Não promover head650_release ou RH_certified.

O runner Arb desta branch reconstrói J e as respostas de momento via as fórmulas de recompute_increment.py, com opção Bessel cilíndrica independente. Sem acesso aos arquivos privados de recintos, gerar novos intervalos não equivale a cotejar os recintos arquivados. Os checkpoints guardam contexto, bytes e SHA. O backend historical é uma recuperação auxiliar de B, não uma prova independente da representação Bessel.
