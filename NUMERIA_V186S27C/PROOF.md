# V186-S27C — Autenticação, quadratura e Schur em dois níveis

## Recintos diádicos e acumulação exata

O construtor Arb de um diádico recebe a tupla inteira `(mantissa, expoente)`. A mesma leitura vale para os dois extremos e para o piso escalar. O registro histórico do S26 usa NMRD1 com escala comum $2^{-768}$. Para converter um extremo antigo $x$ para essa escala calculamos $\lfloor 2^{768}x\rfloor$ para o inferior e $\lceil 2^{768}x\rceil$ para o superior. A divisão inteira usa o sinal real do numerador. A reconstrução no reticulado contém o intervalo original. Somar os extremos inteiros, separadamente, preserva todos os recintos e é independente da ordem de agregação.

O arquivo no transporte do Actions é identificado pelo run, commit, ID, tamanho e SHA-256. Dentro dele conferimos o conjunto de membros, a unicidade, o SHA-256 do descritor e dos quatro blocos, a forma da matriz, os 144 índices dos nós, o painel, a banda, o beta racional, a geometria e os IDs e hashes de transporte das etapas anteriores. O bloco D deve ser simétrico após a decodificação. O reconciliador rejeita duplicatas, omissões e desvios nas somas dos lotes.

## Grade GL144

A subdivisão de $[0,4500]$ usa quartos até 16, múltiplos de 16 e os extremos das sete bandas. A lista ordenada de 349 painéis tem o mesmo SHA-256 da grade certificada V123. O verificador racional refaz os sinais do polinômio de Legendre nos extremos dos recintos de raiz, a disjunção desses recintos, as cotas das derivadas e os 288 momentos. Para cada painel admitido, a lista dos 144 índices é conferida. A partição é $349=250+4+95$. Os 95 painéis omitidos analiticamente são $0,\ldots,92,96,97$. O restante cobre 254 painéis discretos e 36.576 nós. A aplicação dos débitos analíticos e dos restos de quadratura à forma deslocada final permanece uma premissa separada.

## Métrica projetada real

Os primeiros 400 vetores da geometria `J3600` definem $G_{400}=I_{400}-JJ^T$. A auditoria usa a geometria original com dois hashes, do ZIP e do membro. Como os autovalores não nulos de $JJ^T$ e $J^TJ$ coincidem, a positividade do bloco de ordem 12, $I_{12}-J^TJ$, comprova a positividade de $G_{400}$. Um piso Gershgorin rigoroso $g>0$ nesse bloco dá o piso $\min(1,g)$ de $G_{400}$. O laço confere a métrica depois de arredondar para fora os recintos exportados. A divisão $150+250$ conserva o cruzado $G_{12}=-J_1J_2^T$. O teste métrico é independente da identidade do operador histórico.

## Transferência para a matriz real K400

O bloco bruto $B$ tem forma $762\times250$ e $D$ tem forma $250\times250$ por paridade. Escrever $762=612+150$ distingue a parte que passa pela congruência da cabeça e o novo cruzado da extensão. Os quatro blocos históricos acumulados por painel contêm somente a parte discreta do símbolo. Para obter a matriz K400 deslocada ainda é preciso vincular o prefixo corrigido K150, suas coordenadas, a congruência pelo fator histórico, a métrica cruzada e os termos de polo, borda e reservas na mesma normalização. O hash da matriz transformada é registrado antes de qualquer cálculo de Schur. Os testemunhos congelados devem ser os arquivos certificados, com SHA-256 verificado e orientação triangular explícita.

Suponhamos que esses vínculos estejam demonstrados e que $K=\bigl(\begin{smallmatrix}A&C\\C^T&D\end{smallmatrix}\bigr)$ seja a matriz simétrica deslocada. Seja $W$ o testemunho triangular invertível da cabeça de ordem 150. Revalidamos um piso dirigido $a>0$ de $A'=W^TAW$ sobre os **recintos atuais** e escrevemos $C'=W^TC$. Para uma testemunha pontual diádica $X$ e resíduo $Z=C'-A'X$, vale

$$C'^TA'^{-1}C'=X^TC'+Z^TX+Z^TA'^{-1}Z.$$

Como $A'^{-1}\preceq a^{-1}I$, o Schur verdadeiro domina

$$K_{250}^{-}=D-X^TC'-Z^TX-a^{-1}Z^TZ.$$

Um teste Gershgorin dirigido, ou LDL intervalar com todos os pivôs estritamente positivos, certifica sua positividade. A versão usa os pivôs somente como critério de positividade, enquanto a margem espectral vem de uma desigualdade própria. Para um eventual testemunho triangular invertível $V$ da cauda, pode-se aplicar o mesmo teste depois da congruência $V^TK_{250}^{-}V$. Interseções entre recintos do prefixo antigo e novo não bastam para reutilizar o piso antigo.

A redução que introduz um débito $UU^T$ no espaço completo só é admitida após o teste dirigido independente de $K-UU^T$. Isso revalida o cruzado e a cabeça com o débito incluído. Em caso inconclusivo, preserva-se o candidato sem redução. Um menor Schur intervalar inconclusivo não refuta a matriz original.

O teste numérico, quando executado sobre uma matriz fornecida, certifica a transferência para essa hipótese de entrada. A proveniência dos dados e a identidade do minorante são condições matemáticas independentes. Os indicadores de L2, L3 e RH ficam falsos nesta etapa.
