# NUMERIA V185-J — replay histórico dos grupos V179/V180

Auditoria local em inteiros exatos na malha 2^-768, a partir dos ledgers autenticados V184, da regra V123 e dos volumes originais. V180: 15/15 grupos, 5 painéis, 1.986.000 extremos, 60 entradas de manifestos. V179: 21/21 grupos, 7 painéis, 2.780.400 extremos, 78 entradas de manifestos. Em ambas as versões, todos os extremos somados coincidiram com o incremento e o acumulado publicados. Os 1.728 nós são representados nos checkpoints, não reavaliados em Arb.

Incrementos autenticados:
- V180: 7cdbfc96d1667f89e5261083f77c5a60ae5a8c101f11bbe20530a931bb650269
- V179: e7f0b49eb552c1e9c29a2b8c9750d9a465635c4d2762925a8ad0fc7c2be8ad6f

O replay cilíndrico continua em 12/248 painéis cotejados. O workflow V185-I para 122–126 foi publicado no commit a2a3518e1992f16d42fff993e4853006f72f6956, mas não retornou run de push na consulta. Este commit registra as novas evidências e permite uma nova tentativa de disparo pelo evento push, sem alterar o workflow ou a main. Os arquivos históricos volumosos ficam locais. Nenhum flag de liberação promovido.
