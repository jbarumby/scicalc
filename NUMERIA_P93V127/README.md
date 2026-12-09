# NUMERIA P93–V127: auditoria do painel 0 e redução analítica de quadratura

Escopo: evidência intermediária; não é a liberação 650+12. Base histórica V97 commit f0be347e9bf33ce37e1e094308253d61df189557.

## Evidência recebida
- `evidence/blocks_bd.json`: SHA-256 3ed46bca4b05caa5f3c9c728f4eab64da22d5fb0e3ce8dec0fca6b1b25920670; 1310884 bytes; blob Git d8ac99c8f7be65f6888717e090f8be788cecfca6 (identidade remota confirmada).
- ZIP original NUMERIA_P93V126_BLOCKS_BD.zip SHA-256 c722b3c034a3b5445a1e6303b76de35cc38e5fe2a08064781e8fe4bd008e0708.
- Relatório original MONTAGEM_BLOCOS_BD_V126.md SHA-256 b4f0752eaabf38e067fbce20499f68c7f363fea45260e24a6fe32758ec2a465c.
- ZIP íntegro, 16+8 hashes dos manifestos conferidos; 11 testes em Python normal e 11 em -O executados localmente; JSON normal/-O arquivados idênticos. Não se repetiu nesta auditoria a execução completa de blocks_bd.py.
- Cholesky recalculada da Gram histórica (SHA-256 04ed6e3d3e7c5cc0d7b149da798657372130f13bf0ae9b2770ad03152e22e68a): todos os 78 recintos triangulares por paridade contidos nos recintos recuperados por ação.
- Nós GL144 V123 vs painel 0: 144/144 sobreposições e contenções; pesos escalados por 1/8: 144/144 sobreposições, 134/144 contenções. A sobreposição não é prova de igualdade de objetos arbitrários.

## Correção conceitual
B_panel0 (144 x 12) = W_i u_m(t_i) é acoplamento nodal, NÃO o bloco cruzado 612 x 50 de V118. D_panel0 usa modos crus, não v=f-Ju, e não inclui beta. Não somar esses blocos auxiliares diretamente à cabeça certificada. Para o operador regular e direcional, com a0(t)=[Legendre600,u(t)], v(t)=f(t)-J u(t), montar B=sum W (s-beta) a0 v^T, D=sum W (s-beta) v v^T. Acrescentar separadamente reserva complementar, perdas escalares e borda, com débito único.

## Novo limite analítico para os primeiros 78 painéis
Q600 remove todos os polinômios de graus <1200 em cada paridade. Taylor de ordem 1199 para cos(tx)/sin(tx) em x, com resto real <= (a t)^1200/1200!, e norma do vetor k_t <= 2, implica ||Q600 k_t|| <= r(T)=2(1.568 T)^1200/1200! para 0<=t<=T. V=(I-Pi_loc)F tem norma <=1 e imagem no complemento de P600; assim ||V* k_t|| <= r(T). A0 é isometria, ||A0*k_t||<=2. Para o símbolo efetivo |s-beta|<=22 (cap histórico 21; max beta arquivado <1), pesos GL positivos e soma T, tanto na integral quanto na regra GL exata:
||B_[0,T]||_2 <= 44 T r(T),
||D_[0,T]||_2 <= 22 T r(T)^2.
Com T=240, a aritmética racional exata verifica B<10^-80, D<10^-165. Os fatores V120 satisfazem ||R||_F<10^57 em ambas as paridades. Logo a perturbação conjunta precondicionada de omitir apenas essas contribuições GL é <10^-22 (usar débito em vez de declarar zero). 78 dos 349 painéis, 11232 das 50256 abscissas, podem ser substituídos por esse orçamento, restam 271 painéis/39024 abscissas. Não omitir borda, identidade, polos, ou reserva; não duplicar o erro analítico GL144 histórico. Para comparar com recintos candidatos, incluir explicitamente o orçamento omitido.

Premissas: mesma base ortonormal histórica, mesmos coeficientes beta e cap histórico; os dados V123/V120/V124 são externos a este commit. `verify_skip.py` verifica as cotas racionais com os arquivos de origem. Este é um limite de operador, não cota por entrada nem certificado completo. head650_release=false; candidate_quadrature_replayed=false; crossing_certified=false; RH_certified=false.
