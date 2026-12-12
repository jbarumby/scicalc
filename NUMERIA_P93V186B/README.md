# NUMERIA P93 V186-B — segundo momento e cotejo de dois lotes

Continua V186-A, sem alteração do runner. CI 49026107432: plan e prepare passaram; grouped-146-151 e grouped-157-161 passaram; grouped-152-156 e grouped-162-166 ainda em andamento na última consulta.

## Novos resultados locais

Painéis 146,147,148,149,151,157,158,159,160,161: 1440 nós; 612000 C sobrepostos, 270835 contidos; 50000 D integralmente contidos. Zero disjunções. Artefatos autenticados e produtos GMP exatos com R original. Um lote local atingiu timeout após emitir recibos parciais; os testes restantes foram retomados e concluídos. 1872000 avaliações nodais de Bessel a 1536 bits. V171 e V170: 30/30 grupos históricos reproduzidos, 3972000 extremos, 121 entradas de manifestos; igualdade exata de incrementos e acumulados em Python -O. A consolidação normal e -O produziu JSONs idênticos.

Cobertura acumulada (incluindo V186-A): 45/248 painéis, 6480 nós, 2979000 recintos, 1288855 C contidos, 225000 D contidos, 0 disjuntos, 255/711 grupos históricos. O checkpoint local do painel 144 continua pendente de recuperação.

## Segundo momento do resolvente

M=R^T R, nu=||R||_F^2, a=gamma-e, b=a-h*nu>0. Pelo cálculo funcional,

C^T(aI-hM)^(-1)C <= C^TC/a + h(RC)^T(RC)/a^2 + h^2(MC)^T(MC)/(a^2*b).

A diferença entre a cota de primeira ordem e a de segunda ordem é h^2 C^T M(nu I-M)C/(a^2*b), positiva semidefinida. Aplicado aos dados originais com GMP, malhas diádicas e testemunhos exatos, verificados também em Python -O.

| Paridade | theta | piso físico condicional | Schur m=1 | Schur m=2 |
|---|---:|---:|---:|---:|
| par | 7947/8000 | 7.714303182526808e-113 | 0.0002364600078632697 | 0.00023646760490242963 |
| ímpar | 993551/1000000 | 2.3601776953456994e-108 | 7.49355407464916e-06 | 7.512202370234898e-06 |

A primeira ordem também passa com o mesmo testemunho e o mesmo h: a melhoria do piso decorre principalmente da busca mais fina, não exclusivamente do segundo momento. Resultados condicionais, sem certificação integral da forma de Weil. Nenhum flag de liberação promovido.

Pacote local NUMERIA_P93V186B_MOMENTO2_COTEJO_10_PAINEIS.zip SHA256 b44b5afe4a1759fd8035fbebcad37b0aea14403f507f7d1e2ccb28db5fc3a2d6; 53 entradas de manifesto verificadas. Inclui scripts, demonstração, logs e recibos. Originais volumosos não incluídos. Não iniciou nova CI enquanto os dois lotes anteriores continuam. Main intacta.
