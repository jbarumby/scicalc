# NUMERIA P93–V185-B

Validação da transformação publicada na V142 e auditoria independente de parcelas do integrando GL144. Esta branch parte do último commit acessível do PR #125, que contém o relatório da V184. A V185-A e os recintos originais não foram encontrados nas fontes consultadas. Os arquivos históricos foram preservados.

## Coordenadas da V142

Para $R$ na malha $Q=2^{800}$ e os recintos de respostas na malha $S=2^{768}$, escreva $a_i\in[l_i,u_i]/S$ e $R_{ij}=r_{ij}/Q$. Para a coordenada $j$, some exatamente $\min(r_{ij}l_i,r_{ij}u_i)$ e $\max(r_{ij}l_i,r_{ij}u_i)$ e divida por $Q$, com piso e teto matemáticos. Usar um raio máximo por coluna também é válido e pode alargar o recinto. A versão com extremos dispensa uma escolha de ponto médio na malha quando $l_i+u_i$ é ímpar.

O acumulado V142 contém $C=R^\mathsf{T}B$. A transição converteu os dez painéis anteriores de $B$ para $C$ e acrescentou o $C$ direto do painel 109. Os 40 elos seguintes somam extremos de $C$ e $D$ na mesma malha, com conjuntos disjuntos de painéis e contexto comum. O verificador usa recibos normalizados. A admissão de cada recibo depende da autenticação dos bytes brutos e do conversor sem perda. Os testes de adição usam matrizes de controle.

## GL144

Para um painel de comprimento $d$, a elipse de Bernstein $\rho=4$ tem altura $15d/16$ e avança $9d/16$ além de cada extremidade. O símbolo estende a parte digama como a média de $\psi(1/4+iz/2)$ e $\psi(1/4-iz/2)$. O teste verifica a separação de polos e usa a recorrência para deslocar os argumentos à metade direita. Para $w$ deslocado, a integral de Binet dá o resto após $\log w-1/(2w)$ limitado por $1/(12\operatorname{Re}(w)^2)$, pois $|(w+iu)(w-iu)|\ge\operatorname{Re}(w)^2$. O produto das respostas tem cota $(2a/\pi)e^{2a|\operatorname{Im}z|}$ na base ortonormal. Uma envoltória $M$ dá erro em norma de operador de até $16dM/(3\cdot4^{288})$: a regra positiva é exata até o grau 287 e a integração e a quadratura têm massa $d$.

Os testes de integrando usam seis nós reconstruídos dos painéis 109 e 333. Comparam a digama com expansão e resto de Binet, e a recorrência esférica histórica com Bessel cilíndrica em Arb. São produtos Fourier–Legendre crus, com pesos e beta históricos. O replay do integrando enriquecido depende de $U,J,R$ e dos recintos V123 e V142.

## Insumos para o teste das 662 dimensões

- ZIP V142 e o predecessor V141, incluindo o $B$ original, o fator $R$ e os seis grupos do painel 109, com manifestos.
- Os 41 pares de ledger e soma C/D de V142 a V182, mais os incrementos originais dos 40 elos. O relatório V184 registra a conferência anterior da linhagem.
- Arquivo V123 da GL144, geometria V116, dados de momentos e o arquivo ou commit V185-A.
- Recintos V118/V122 para vincular o mesmo fator e a mesma cabeça ao Schur nas duas paridades.

A cota GL144 histórica já faz parte do orçamento da V97. Ela só deve ser vinculada à montagem após autenticar a mesma regra e normalização. O piso nas coordenadas precondicionadas é diferente do piso na métrica física $\operatorname{diag}(R^\mathsf{T}R,G)$. A auditoria não promove indicadores de certificação.
