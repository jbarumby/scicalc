# Identidade do operador e piso na métrica física

Fixe uma paridade no espaço de funções com suporte em $[-a,a]$, com a largura racional da V97 e a transformada inteira normalizada por $1/\sqrt\pi$ em frequência positiva. Escreva $A_0=[P_{600},U_{600}]$ para a síntese ortonormal das 612 direções antigas, usando $P_{600}$ para indicar suas colunas. O projetor de localização é $\Pi=A_0A_0^*$. Se $F$ contém os 50 modos de Legendre seguintes e $J=F^*U_{600}$, as novas colunas são $V=(I-\Pi)F$. Temos

$$
A_0^*V=0,\qquad G=V^*V=I-JJ^*,\qquad 0\prec G\preceq I.
$$

A última desigualdade inferior exige o recinto de $J$ da geometria utilizada. A V183 obteve pisos superiores a $0{,}9669$ e $0{,}9618$ para as duas paridades a partir do recinto V126. Como $V=F-\Pi F$, acrescentar $V$ à cabeça antiga gera o mesmo espaço que acrescentar $F$. Esse espaço é a soma dos 650 modos com os momentos projetados fora deles. Para a coordenada conjunta mudada por $\operatorname{diag}(R,I)$, a métrica física é $\operatorname{diag}(R^*R,G)$. A localização física continua $\Pi$, de modo que $V$ pertence ao seu complemento. [Geometria e débitos V183](../NUMERIA_P93V183/NONQUADRATURE.md)

## Respostas de frequência e identidade dos integrandos

Seja $k_{t,p}(x)=\cos(tx)/\sqrt\pi$ na paridade par e $k_{t,p}(x)=\sin(tx)/\sqrt\pi$ na ímpar. Use a mesma convenção de fase nos momentos e nos modos de Legendre. A resposta do modo de grau $n$ na sua paridade é

$$
\phi_n(t)=(-1)^{\lfloor n/2\rfloor}\sqrt{2a(2n+1)/\pi}\,j_n(at).
$$

Ao avaliar as respostas novas, o núcleo residual remove os primeiros 600 modos por paridade. Tome $N=1200$, $x=as$ e $y=at$. Pela recorrência $(2n+1)j_n(x)=x(j_{n-1}(x)+j_{n+1}(x))$, a diferença dos termos com $1/x$ e $1/y$ telescopa. Para $x\ne y$,

$$
\sum_{n=N}^\infty(2n+1)j_n(x)j_n(y)
=\frac{xy}{y-x}\big(j_{N-1}(x)j_N(y)-j_N(x)j_{N-1}(y)\big).
$$

O termo de bordo no infinito se anula pela cota de Poisson $|j_n(x)|\le |x|^n/(2n+1)!!$. Multiplique por $a/\pi$ e some a parcela refletida $s\mapsto -s$ na paridade par ou subtraia na ímpar. Como $N$ é par, a parcela refletida tem denominador $t+s$ e numerador com sinal positivo entre os dois produtos. A soma ou diferença seleciona a paridade com o fator de normalização $2a/\pi$. Os átomos excepcionais têm $s>4500$ e as abscissas regulares têm $0\le t\le4500$, o que separa os denominadores. A fórmula exata estabelece o mesmo núcleo para um cálculo por Bessel cilíndrica, por recorrência ou por fórmula finita de Hankel. [Recinto de resposta](../NUMERIA_P93V185B/recompute_increment.py) · [Auditoria V185-E](../NUMERIA_P93V185E/PROOF.md)

O cotejo dirigido local usou o primeiro átomo do primeiro bloco de `nodes.json` da V97, autenticado pelo SHA-256 histórico, e a ordem de nós `legendre_p_root` do Arb com índices 0, 72, 143 e 0 nos intervalos $[720,736]$, $[736,752]$, $[800,816]$ e $[4250,4256]$, respectivamente. Comparei o núcleo sinc diminuído da soma dos 600 modos da paridade com a fórmula de bordo usando Bessel cilíndrica nos graus 1199 e 1200. Em 3072 bits, os oito recintos de diferença contiveram zero e tiveram módulo menor que $10^{-879}$. O cotejo alcança esses oito valores do núcleo. [Núcleo sinc e normalização](../NUMERIA_P93V88/gram.py)

Escreva $W$ para os 12 momentos verdadeiros e $Q_{600}=I-P_{600}$ quando $P_{600}$ denota o projetor. Com $W^*Q_{600}W=LL^*$, temos $U_{600}=Q_{600}WL^{-*}$. Se a substituição do momento $W_i$ pelos átomos racionais tem erro Hilbert no máximo $\xi_i$, o erro na ação sobre $k_{t,p}$ após projetar é no máximo $\xi_i\|k_{t,p}\|\le\xi_i\sqrt{2a/\pi}$ para $t$ real. O erro sobre um modo Legendre unitário fica abaixo de $\xi_i$. Esses limites entram antes de multiplicar pelo $L^{-1}$ encerrado. Para Bessel em intervalo real, a representação integral com $|P_n|\le1$ dá $|j_n'|\le1/2$ e, portanto, custo máximo de metade do raio do argumento. Essas são fontes distintas de erro intervalar.

Com $u(t)=U_{600}^*k_{t,p}$, escreva $a(t)=A_0^*k_{t,p}$ e $v(t)=V^*k_{t,p}=F^*k_{t,p}-Ju(t)$. O símbolo regular no corte $4500$ é

$$
s(t)=\Re\psi(1/4+it/2)-\log\pi-2
-\sum_{(q,r)}2\frac{\log r}{\sqrt q}\cos(t\log q),
$$

com as doze potências primas históricas de 2 a 19 e rótulo primo $r$. A contribuição de 23 entra pela absorção de borda. Em cada uma das sete bandas $j$, $\beta_j=21^2g_j/(w_j\mu)$ é o coeficiente direcional, com $g_j$ a cota de concentração exterior, $w_j$ o peso de Young e $\mu>0$ o piso exterior comum. Nas abscissas GL144 relevantes, usando $\omega_i$ para o peso de quadratura, os blocos sob verificação são exatamente

$$
B=\sum_i\omega_i(s(t_i)-\beta_{j(i)})a(t_i)v(t_i)^*,\qquad
C=R^*B,\qquad
D=\sum_i\omega_i(s(t_i)-\beta_{j(i)})v(t_i)v(t_i)^*.
$$

Verificar $C$ requer o mesmo $R$ usado na cabeça antiga e no acumulado. O produto pode ser aplicado às respostas antes da soma ou ao bloco $B$ após a soma. As duas expressões algébricas coincidem e seus recintos dirigidos podem ter larguras diferentes. O hash do acumulado e a adição histórica de extremos vinculam os arquivos de execução. O cotejo de integrandos requer verificar também as abscissas, os pesos, a ordem de paridade, as bases, os termos assinados e o fator de cada contribuição. [Ponte beta](../NUMERIA_P93V183/beta.py) · [Transformação V142](../NUMERIA_P93V142/README.md) · [Cotejos V185-M](../NUMERIA_P93V185M/README.md)

## Cobrança única no minorante

Denote por $H_{97}$ a cabeça física antiga, com suas perdas históricas já pagas, e por $A_R=R^*H_{97}R$ a cabeça na coordenada precondicionada. As penalidades ordinária e excepcional com a complementação excepcional de Young têm suporte em $\Pi$. Seus blocos misto e novo se anulam, inclusive a perda GL24 localizada. Na aproximação histórica, o polo usa a projeção em $P_{600}$. A parcela nova desse polo é zero e seu resto de truncamento integra a perda global $\ell_p$. A identidade, a reserva de localização no complemento e a perda física global dão $(2-c_p-\ell_p)G$ no bloco novo e zero no cruzado. Use $c_p$ da mesma partição e dos mesmos fatores de Young V87, incluindo a reserva excepcional $\eta$ já incorporada. A cota exterior comum continua válida quando se cobra o teto mais conservador na prova de $\mu$. [Orçamento V87 e montagem histórica](https://github.com/jbarumby/scicalc/blob/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V97/pilot.py)

O restante analítico GL144 é uma cota em norma de operador sobre a forma inteira antes da congruência. Para a componente regular, estenda analiticamente a digama por $\big(\psi(1/4+iz/2)+\psi(1/4-iz/2)\big)/2$ e a energia de Fourier por $\Phi_f(z)\overline{\Phi_f(\bar z)}$. Cauchy–Schwarz dá o mesmo teto para todo vetor unitário de suporte em $[-a,a]$. Nas elipses de Bernstein de parâmetro 4, a estimativa de Binet é dirigida porque $|(w+iu)(w-iu)|\ge(\Re w)^2$ para $\Re w>0$. Uma série de Chebyshev majorada por $2M4^{-k}$ e a exatidão até grau $2n-1$ dão erro de integração no máximo $16LM/(3\,4^{2n})$ para painel de comprimento $L$. A positividade dos pesos e sua soma $L$ controlam a aplicação da regra ao resto. Subdividir o painel nas fronteiras das bandas conserva a soma de comprimentos e diminui o tamanho das elipses. Com $n=144$, a perda regular histórica é $16(16\cdot100+4484\cdot10^{41})/(3\,4^{288})$. O teto direcional usa essa cota multiplicada por $\max_j\beta_j$. A perda física $\ell_p$ já inclui esses termos na cabeça antiga e estende-se como $\ell_pG$ ao bloco novo. A V185-G reconstrói os recintos de abscissas e pesos por sinais inteiros, vincula as linhas e o cronograma por digests canônicos da V123 e verifica os 288 momentos. [Replay das envoltórias GL144](../NUMERIA_P93V185B/gl_audit.py) · [Vínculo dirigido à regra V123](../NUMERIA_P93V185G/bound_rule.py)

O acumulado omite 95 painéis por cota analítica e seis por cota localizada. A omissão substitui somente a contribuição **discreta** ao cruzado e à diagonal nova. Conservam-se os restos analíticos da regra completa. Para a borda, o vetor antigo e sua carga permanecem em $A_R$. A correção que falta tem apenas os novos blocos da avaliação de posto um. A ponte beta mede apenas uma troca de coeficientes com toda a geometria, pesos e respostas fixos. Se o mesmo coeficiente exato já foi usado, sua diferença aritmética é zero. O teto histórico pode ser mantido conservadoramente. [Replay das omissões](../NUMERIA_P93V183/beta.py) · [Auditoria de borda e omissões V184](../NUMERIA_P93V184/README.md)

Se a soma dos tetos aplicáveis em norma precondicionada é $e$, o bloco

$$
\begin{pmatrix}A_R&C\\C^*& D_0\end{pmatrix}-eI,
\qquad D_0=D+(2-c_p-\ell_p)G,
$$

minora a forma suficiente no espaço de 662 dimensões. Cada débito de norma entra uma vez. A versão conservadora usa $e=10^{-8}+10^{-11}+10^{-214}$ já nas coordenadas $(R,I)$. Alternativamente, para erros misto e novo limitados separadamente por $b$ e $d$, uma única aplicação de Young dá o débito $\operatorname{diag}(\zeta I,(d+b^2/\zeta)I)$, $\zeta>0$. O intervalo aritmético de cada entrada continua dirigido em ambas as opções.

## Schur com a métrica completa

Seja $h>0$ a margem física a testar, $M=R^*R$ e $A_R\succeq\gamma I$ para a mesma cabeça e o mesmo fator. Escreva $a_*=\gamma-e$ e $L=a_*I-hM$. Com $L\succ0$, basta verificar em ordem 50

$$
D_0-eI-hG-C^*L^{-1}C\succ0.
$$

Isso segue da monotonicidade inversa de Loewner para o bloco superior deslocado e do complemento de Schur. A desigualdade estrita certifica a forma maior que $h\operatorname{diag}(M,G)$ nas coordenadas precondicionadas. O termo $hG$ é avaliado com o mesmo recinto de $J$. O limite escalar da V185-B substituía $L$ por um piso em toda direção superior. Com a métrica completa, a inversão atua apenas sobre as colunas do cruzado.

Uma primeira melhoria precisa somente de um produto $RC$ e nenhum produto denso $R^*R$. Com $\nu\ge\|R\|_2^2$, $a_*>0$ e $r=h\nu/a_*<1$, o cálculo funcional da matriz positiva $M$ dá

$$
C^*L^{-1}C\preceq\frac{C^*C}{a_*}
 +\frac{h}{a_*(a_*-h\nu)}(RC)^*(RC).
$$

De fato, $(1-rx)^{-1}\le1+rx/(1-r)$ para $0\le x\le1$. A cota com o produto $RC$ é no máximo $C^*C/(a_*-h\nu)$ por $(RC)^*(RC)\preceq\nu C^*C$. Assim ela conserva o acoplamento com as direções onde a métrica completa atua pouco. Pode-se tomar $\nu=\|R\|_F^2$ calculada em inteiros no fator diádico autenticado. De forma mais geral, com $K=M/\nu$ e $E_k=C^*K^kC$,

$$
C^*L^{-1}C\preceq\frac1{a_*}\left[\sum_{k=0}^{m-1}r^kE_k+\frac{r^m}{1-r}E_m\right].
$$

Em cada passo, $E_{k+1}\preceq E_k$. A diferença entre os testes consecutivos é $r^{m+1}(E_m-E_{m+1})/(a_*(1-r))\succeq0$. Tanto $K$ quanto seus momentos podem ser aplicados por pares de produtos triangulares com $R$ e $R^*$. Os produtos com sinal preservam o cancelamento antes do arredondamento. Uma avaliação dirigida dos pequenos Gram e do Schur basta para o teste.

Para ver uma melhora estrita, tome $M=\operatorname{diag}(1,1/4)$, $C=(0,1/2)^*$, $D_0=G=1$, $a_*=\nu=1$, $e=0$ e $h=3/5$. O Schur suficiente que usa só $C^*C/(a_*-h\nu)$ vale $-9/40$. A fórmula com $RC$ produz o piso $9/160>0$. A inversa exata de $L$ dá $9/85$. A diferença vem do acoplamento estar na direção de menor métrica superior.

Para um teste mais próximo da inversa, fixe uma proposta diádica $X$ de dimensão $612\times50$, calcule $Z=C-LX$ com recintos e obtenha $L\succeq bI$ para $b>0$. Por completar quadrados,

$$
C^*L^{-1}C
=X^*C+C^*X-X^*LX+Z^*L^{-1}Z
\preceq X^*C+C^*X-X^*LX+b^{-1}Z^*Z.
$$

Tome, por exemplo, $b=a_*-h\nu$. Uma cota mais fina para $\nu$ pode usar $\sqrt{\operatorname{tr}(M^2)}$ quando for menor que o traço. Também se pode substituir $L$ pelo bloco superior deslocado íntegro se os recintos de $A_R$ estiverem disponíveis. Uma solução aproximada para $X$ serve apenas de proposta. Com $b$ dirigido e o residual efetivamente encerrado, o teste é válido sem fatorar outra vez toda a cabeça de ordem 662.

## Dados e alcance

O resumo público V108 fixa as cotas diádicas inferior física e precondicionada de ambas as paridades e o SHA-256 do fator. A V185-E relata, sobre os originais, congruência por produtos inteiros da cabeça antiga e transformação exata na malha $2^{-800}$. A V185-M relata cotejo independente de 29 dos 248 painéis montados. O ZIP V182 recebido tem o acumulado e a partição autenticáveis. As entradas de $R$ e os originais completos dos grupos não estão presentes neste checkout. A avaliação dos novos limites que usam $RC$ requer o fator original autenticado. O fator regenerado da V185-B, com hash diferente, permite ensaios diagnósticos. A identidade com a execução V182 depende do fator original ou de uma prova protocolada de igualdade dos coeficientes. [Resumo V108](../NUMERIA_P93V185B/v108-head-summary.json) · [Auditoria V185-E](../NUMERIA_P93V185E/local-audit.json) · [Estado V185-M](../NUMERIA_P93V185M/README.md)

Um piso estrito precisa do mesmo $R$, do mesmo $H_{97}$ e da identidade dos blocos regular e direcional com a geometria acima, além do vínculo dos débitos aos recintos executados. A montagem e as margens têm alcance no espaço de 662 dimensões em cada paridade. O cruzamento da janela depende da cabeça exterior de $3675+12$ e do acoplamento ao seu complemento. Os indicadores de liberação da cabeça, cruzamento e Hipótese de Riemann permanecem falsos nesta etapa.
