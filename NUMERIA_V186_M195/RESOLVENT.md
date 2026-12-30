# M195 · Resolvente, junção de janelas e controle de borda

Seja $\lambda(L)$ o fundo da forma S37 no intervalo de **comprimento**
$L$, com as duas paridades e todos os modos. Provaremos
$$
 \boxed{\lambda(L')\ge\min(\lambda(L),2^{-8})-2^{14}(L'-L)}
 \quad(3{,}22\le L\le L'\le3{,}39).                         \tag{1}
$$
O coeficiente da perda é independente do inverso do piso antigo.
A conclusão permite conservar metade de qualquer piso $2^{-S}$ da
M194 ou M195, $S\ge484$, acrescentando $2^{-S-16}$ à
**semilargura**, se a semilargura de partida está em $[1{,}61,1{,}69]$.
Da [M194](../NUMERIA_V186_M194/PROOF.md) segue, em particular, o
piso $2^{-485}$ até $1{,}65+2^{-500}$. Comparado ao passo por
semigrupo de M194, há um fator $2^{87}$ no incremento.
A perda absoluta em (1) ainda pode esgotar um piso positivo.
O obstáculo para todas as larguras é examinado em
[UNIFORM_EXTENSION](UNIFORM_EXTENSION.md).

## 1. Domínio e blocos

Ponha $H_L=L^2(0,L)$ complexo, produto interno antilinear à esquerda.
Todas as translações usam extensão por zero, denotada $J$. Tomamos
$F_f(\xi)=\int_0^L f(x)e^{i\xi x}\,dx$ e o domínio de forma
$$
 \mathcal D_L=\{f\in H_L:\int_{\mathbb R}\log(2+|\xi|)|F_f(\xi)|^2d\xi<\infty\}.
$$
Usamos
$$
 \alpha(\xi)=\Re\psi(1/4+i\xi/2)-\log\pi,\quad
 \alpha_0=\alpha(0),\quad G(u)=e^{-u/2}/(1-e^{-2u}),\ u>0.
$$
A identidade de [SYMBOL, §1](../NUMERIA_V186_M194/SYMBOL.md) é
$$
 \mathcal E_L[f]=\int_0^\infty G(u)\|Jf(\cdot+u)-Jf\|_2^2du
 =\int_{\mathbb R} (\alpha(\xi)-\alpha_0)|F_f(\xi)|^2\frac{d\xi}{2\pi}.
$$
Na integral da digama, a mudança de variável que dá $G$ produz
$2(1-\cos(\xi u))$ no integrando, precisamente o multiplicador
da diferença ao quadrado. Por Tonelli e Plancherel a identidade
vale para energias estendidas. O multiplicador é não negativo,
limitado inferiormente por $\frac12\log(1+4\xi^2)$ pela comparação
da série da digama com sua integral, e cresce como $\log|\xi|+O(1)$.
A forma é fechada, densa e com imersão compacta do domínio com
norma de forma em $H_L$. De fato o corte de Fourier a uma banda
finita após $J$ é Hilbert–Schmidt e o operador na banda complementar
tende a zero nessa norma pela cota do multiplicador.

Seja $T_L$ a soma das translações assinadas $d_i=\pm\log q$ para
$q=p^k$, $p$ primo e $k\ge1$, com coeficiente $\kappa_i=\log p/\sqrt q$,
tomando $|d_i|<L$. Seja $\Pi_L$ o operador de núcleo
$2\cosh((x-y)/2)$. São limitados e autoadjuntos. A realização de
Friedrichs da forma física é
$$
 A_L=\alpha_0 I+E_L-T_L+\Pi_L,
$$
onde $E_L$ é o operador associado a $\mathcal E_L$. Seu domínio
de operador é $\operatorname{Dom}E_L$, ou seja, os $f\in\mathcal D_L$
para os quais a forma polarizada contra $f$ é contínua na norma
$L^2$. Seu resolvente é compacto e o espectro é limitado inferiormente.
A reflexão $x\mapsto L-x$ comuta com a forma e o operador. A translação
ao centro recupera as duas paridades físicas da M194.

Considere agora $H_L\oplus H_h=H_{L+h}$ com a segunda faixa começando
em $L$. O bloco $C:H_h\to H_L$ é definido, para $0<u<L$, por
$$
 (Cg)(L-u)=\int_0^h [2\cosh((u+v)/2)-G(u+v)]g(v)\,dv
 -\sum_{0<d_i<L+h}\kappa_i\,\mathbf1_{0<d_i-u<h}\,g(d_i-u).
$$
A orientação inversa já está no adjunto. A parte singular tem norma
no máximo $\pi/2+\sqrt{Lh}$ por $G(s)\le1+1/(2s)$ e a desigualdade
de Carleman, demonstrada por Minkowski em SYMBOL, §2. Esta cota vale
também em módulo ao truncar os saltos abaixo de $\varepsilon$.
Truncada a forma, a identidade de blocos vale em todo $L^2$.
Ao desfazer o truncamento, o cruzado converge absolutamente e a
energia dos saltos cresce monotonamente, tanto na união quanto em
cada faixa isolada. Logo o domínio de forma é exatamente
$\mathcal D_L\oplus\mathcal D_h$. Como $C$ é limitado, o domínio
de operador também é soma direta e os blocos diagonais são
$A_L,A_h$. Estes fatos não exigem sinal positivo.

## 2. Inversões, resíduo variacional e absorção ponderada

Até o fim desta seção suponha $A=A_L\succeq\ell I$, $\ell>0$.
Então $A^{-1}:H_L\to\operatorname{Dom}A$ e
$A^{-1/2}:H_L\to\mathcal D_L$ são limitados, inclusive com as
respectivas normas de gráfico. Pelo cálculo funcional
$$
 A^{-1}=\int_0^\infty e^{-s A}\,ds,\qquad
 A^{-1/2}=\pi^{-1/2}\int_0^\infty s^{-1/2}e^{-s A}\,ds .
$$
As integrais convergem em norma de operadores sobre $H_L$
pelo majorante $e^{-s\ell}$. Com $b=Cg$ o mínimo da forma em
$f$ antigo é atingido em $-A^{-1}b$, por completar o quadrado de
$A^{1/2}f+A^{-1/2}b$. A forma de Schur é
$A_h[g]-\langle Cg,A^{-1}Cg\rangle$, em $\mathcal D_h$.

Para um ponto proposto $x\in\operatorname{Dom}A$ e $r=b-Ax$, vale
$$
 \langle b,A^{-1}b\rangle=
 2\Re\langle b,x\rangle-A[x]+\langle r,A^{-1}r\rangle,\qquad
 0\le\langle r,A^{-1}r\rangle\le\ell^{-1}\|r\|^2 .
$$
A igualdade decorre de expandir o último termo. Para $x$ apenas
no domínio de forma pode-se tomar diretamente o resíduo
$A^{-1/2}b-A^{1/2}x$ e sua norma ao quadrado. Uma versão anisotrópica
usa qualquer forma fechada positiva $B$ com piso positivo,
$\operatorname{Dom}B^{1/2}\supseteq\mathcal D_L$ e $B\preceq A$ nas
formas. Então
$$
 \langle r,A^{-1}r\rangle=
 \sup_{y\in\mathcal D_L}(2\Re\langle r,y\rangle-A[y])
 \le\|B^{-1/2}r\|^2 .
$$
Pode-se tomar $B=\sum_j b_j E(I_j)$ com $E$ a medida espectral de
$A$, intervalos disjuntos cobrindo o espectro e $0<b_j\le\inf I_j$
uniformemente afastados de zero. A soma
$\sum_j\|E(I_j)r\|^2/b_j$ debita cada direção uma vez. Se a solução
proposta já satisfaz a equação na projeção abaixo de $\tau>0$,
a perda no restante é no máximo $\|r\|^2/\tau$, independente
de $\ell$. Mais geralmente,
$$
 \langle r,A^{-1}r\rangle
 =\|E((0,1))r\|^2+
 \int_0^1\|E((0,t])r\|^2\,\frac{dt}{t^2}
 +\|A^{-1/2}E([1,\infty))r\|^2.
$$
Tonelli aplicado à identidade escalar para $1/\mu$ justifica a
fórmula. Em uma forma semidefinida, o supremo é infinito se houver
projeção não nula do resíduo no núcleo. No complemento do núcleo,
só é finito se a integral espectral com peso $1/\mu$ for finita.
Um pseudoinverso que simplesmente descarte o núcleo não verifica
a obrigação sobre o cruzado.

Uma alternativa finita à projeção espectral exata generaliza
SYMBOL, §7. Tome uma síntese ortonormal finita $U$ no domínio de
operador, $Q=I-UU^*$ e $F=U-X$ com colunas de $X$ em
$QH_L\cap\operatorname{Dom}A$. Tome no espaço $QH_L$ um minorante
$B_Q$ com piso positivo da restrição da **forma**. Defina
$$
 R=QAF,\quad M=F^*AF-R^*B_Q^{-1}R,\quad
 J_0=F^* C-R^* B_Q^{-1}QC.
$$
Decompondo $f=Fx+z$ no supremo, $z\in QH_L\cap\mathcal D_L$, o custo
de maximizar em $z$ é no máximo
$\|B_Q^{-1/2}(QCg-Rx)\|^2$. Expandir esse único quadrado e maximizar
em $x$, quando $M\succ0$, dá
$$
 C^*A^{-1}C\preceq C^*QB_Q^{-1}QC+J_0^* M^{-1}J_0 .
$$
Assim $J_0 J_0^*\preceq\nu M$ limitaria o segundo termo por $\nu I$
sem dividir pelo menor piso global. Controlar essa comparação
uniformemente ainda exige tratar as direções quase nulas.

## 3. Regularização sem hipótese de positividade da janela

Daqui até (1) supomos apenas $3{,}22\le L\le B=339/100$. Usamos
$\mathsf P_t=E((-\infty,t])$ para poder incluir também energias
não positivas. A projeção é de posto finito. Para inicializar uma
estimativa ponderada auditamos [SEMIGROUP da M194](../NUMERIA_V186_M194/SEMIGROUP.md).
Na reta e na janela, os semigrupos dos saltos preservam a ordem
e valem
$$
 |J e^{-t E_L} f|\le e^{-t E_\mathbb R} J|f|.
$$
Isto vale também se o núcleo conserva apenas saltos menores que
um corte fixo. Com entrada positiva, a contração módulo não aumenta
a energia ou a distância quadrática à entrada no problema de mínimo
para $(I+\epsilon E)^{-1}$. Logo os dois resolventes são positivos.
Se $u,v$ são suas saídas na janela estendida e na reta, então
$(u-v)_+$ tem suporte na janela e está no domínio por contração.
Testar a diferença das equações com essa função e usar
$(s-t)(s_+-t_+)\ge(s_+-t_+)^2$ dá $u\le v$. A comparação passa
às potências e ao limite forte dos resolventes. Para entradas
complexas tome o supremo de partes reais com fases de um conjunto
enumerável denso.

O módulo da perturbação $-T_L+\Pi_L$ é dominado após extensão pela
convolução positiva na reta com os 32 átomos assinados até 29 e
o núcleo de polo cortado a $[-B,B]$. A massa é menor que 45.
Na expansão de Duhamel do semigrupo de $A_L-\alpha_0 I$, o termo de
ordem $j$ fica dominado pela $j$-ésima potência da convolução vezes
$t^j/j!$ aplicada ao semigrupo livre sobre $J|f|$, por comutação das
convoluções na reta. A perturbação é limitada e a série converge em
norma. Para $t>1/2$ a norma ao quadrado do semigrupo livre de $L^2$
em $L^\infty$ é limitada pela integral de
$\min(1,(2|\xi|)^{-2t})/(2\pi)$, igual a $(1+(2t-1)^{-1})/(2\pi)$.
Aplique o semigrupo perturbado a $e^{t(A_L-\alpha_0 I)}u$ com
$u\in\operatorname{ran}\mathsf P_1$. Essa exponencial inversa só
age no subespaço limitado espectralmente. Para $t=9/16$ e
$-6<\alpha_0<0$ segue
$$
 \|u\|_\infty^2\le e^{2t(1+6+45)}\frac{9}{2\pi}\|u\|^2
 <2^{86}\|u\|^2\quad(u\ne0).                                \tag{2}
$$
Se $L+h\le B$, $0<h\le2^{-500}$, a fórmula de $C^*$ e
$G(s)\le1+1/(2s)$ dão
$$
 |C^*u(v)|\le(27+\tfrac12\log(1/v))\|u\|_\infty,\qquad
 \|\mathsf P_1 C\|^2\le2^{86} h (28+\tfrac12\log(1/h))^2.    \tag{3}
$$
Usamos $B+\sum_{0<d_i<B}\kappa_i+4\sinh(B/2)+\frac12\log B<27$ e
integramos o quadrado com $v=h e^{-s}$. Em seguida melhoramos a
potência de $\log(1/h)$ da estimativa para a parte de energia menor.

## 4. Separação dos saltos e das translações

Fixe $a_0=2^{-15}$ como corte dos saltos, $r_0=2^{-7}$ como corte
espectral e denote por $E_< $ o operador de energia de saltos
$0<u<a_0$ na janela. Ponha
$$
 D=\alpha_0+2\operatorname{atanh}(e^{-a_0/2})+
                 2\arctan(e^{-a_0/2})-r_0,\qquad
 \Gamma=D I+E_< .
$$
O termo acima de $\alpha_0$ e antes de $-r_0$ é
$2\int_{a_0}^\infty G(u)\,du$, por $s=e^{-u/2}$. Verificamos
$7{,}96<D<8$. Expandindo os saltos acima do corte,
$$
 A_L-r_0 I=\Gamma-T_L-K_L,\qquad
 K_L=\text{convolução comprimida com }
 k(y)=\mathbf1_{|y|\le B}
       [\mathbf1_{|y|\ge a_0}G(|y|)-2\cosh(y/2)].
$$
A modificação da energia por saltos acima do corte é limitada,
logo $\operatorname{Dom}A_L=\operatorname{Dom}\Gamma$.
O inverso $\Gamma^{-1}$ é positivo na ordem das funções pelo §3
e tem norma em $L^2$ no máximo $1/D$, sem usar $\lambda(L)$.

### 4.1. Constantes espaciais

Para $x\in[0,B]$, denote por $I(x)$ os saltos $d_i=\pm\log q$
com $x+d_i\in[0,B]$. As relações seguintes também majoram qualquer
subconjunto dessas saídas. Defina
$$
 W(x)=\tfrac{13+7(2x/B-1)^2}{20}.
$$
O cálculo por intervalos em [uniform195.py](uniform195.py) verifica
$$
 \sum_{i\in I(x)}\kappa_i<8{,}321,\qquad
 \sum_{i\in I(x)}\kappa_i^2<4{,}97,\qquad
 (D-2a_0) W(x)-\sum_{i\in I(x)}\kappa_i W(x+d_i)>1{,}42.      \tag{4}
$$
Os 16 pares de potências e bases primas são enumerados até 29,
pois $29<e^B<30$. Dividimos $[0,B]$ em 4096 células fechadas.
Só omitimos um salto se a célula deslocada for comprovadamente
disjunta do intervalo. O maior valor dos dois extremos deslocados
majora o peso em cada célula por convexidade, ainda que um extremo
esteja fora. Para o mínimo sem deslocamento usamos o extremo mais
próximo do centro, que é ponto da grade. Assim os contatos móveis
e o cruzamento de 29 estão cobertos. Na forma exata, naturalmente,
são usadas apenas as translações efetivas.

Escreva $H=|k|$ e tome
$$
 P_0(y)=\mathbf1_{|y|\le B}\,2\cosh(y/2),\qquad
 V(y)=\mathbf1_{a_0\le|y|\le1/4}/(2|y|).
$$
Vale $H\le\max(P_0,V)$. Quando $a_0\le|y|\le1/4$,
$G(|y|)-P_0(y)\le 1/(2|y|)$ e no restante de $[a_0,B]$ em módulo
temos $G(|y|)\le3$ e $P_0(y)\ge2$. Assim
$$
 \|H\|_2^2\le R^2=4(B+\sinh B)+1/(2a_0)<129^2.
$$
A estimativa importante nas translações é
$$
 \left\|\sum_{i\in I(x)}\kappa_i H(\cdot+d_i)\right\|_2<313
 \quad\text{na reta}.                                       \tag{5}
$$
Com $m=\log(1/(4a_0))=\|V\|_1$, os produtos entre duas translações
distintas de $H$ são majorados usando $H\le P_0+V$. O produto
dos dois $P_0$ e os dois produtos mistos custam em conjunto
$Z=4(B+\sinh B)+4\cosh(B/2)m$. Os dois $V$ só se sobrepõem
em medida positiva para distância $b<1/2$. Nesse caso, em cada
ponto, ao menos um dos argumentos tem módulo $\ge b/2$, logo
o produto é limitado pela soma dos dois $V$ dividida por $b$.
O custo adicional é no máximo $2m/b$. Somamos sobre todos os pares
ordenados de saltos distintos com $b=|d_i-d_j|<1/2$, mesmo os
inativos, obtendo $\sum 2\kappa_i\kappa_j/b<349$.
Por (4), a norma ao quadrado em (5) é limitada por
$4{,}97R^2+(8{,}321)^2 Z+349m<313^2$.
O argumento vale para qualquer subconjunto de $I(x)$ pela
positividade dos majorantes. O custo diagonal $R^2$ e esse
controle das translações substituem estimativas mais grosseiras
que multiplicariam todas as massas máximas.

### 4.2. Ação sobre as baixas energias

Para $u\in\operatorname{ran}\mathsf P_{r_0}$ de norma um, ponha
$u_t=e^{t(A_L-r_0 I)}u$. Então $\|u_t\|\le1$ no mesmo subespaço.
Derivando $e^{-t\Gamma}u_t$ em $L^2$ e usando seu limite zero,
$$
 u=\int_0^\infty e^{-t\Gamma}(T_L+K_L)u_t\,dt .               \tag{6}
$$
A derivação é válida no domínio comum de operador e a integral
converge em norma pelo fator $e^{-tD}$. Para explicitar a ação
de $E_<$ usamos, com extensão por zero,
$$
 E_< w(x)=\int_0^{a_0}G(s)
               [2w(x)-w(x-s)-w(x+s)]\,ds .
$$
Para os pesos limitados de variação limitada usados aqui, a
diferença de uma translação de tamanho $s$ tem norma $L^1$ de
ordem $O(s)$ e norma $L^2$ de ordem $O(\sqrt{s})$, inclusive
com saltos nas pontas. Portanto a integral converge em $L^2$ e
também absolutamente quase em toda parte. Os pesos estão no
domínio do operador, por truncamento e passagem à forma polarizada.

Defina
$$
 M_T=\sup_{u\in\operatorname{ran}\mathsf P_{r_0},\ \|u\|\le1}
           \|T_L|u|/W\|_\infty .
$$
É finito por (2), (4) e $W\ge13/20$. Em (6), após tomar módulos
e aplicar $T_L$, o primeiro termo é limitado por $M_T T_L\Gamma^{-1}W$.
Como $\operatorname{Lip}(W)<1$ no intervalo, o custo inferior dos
saltos pequenos é no máximo
$2\int_0^{a_0}s G(s)ds\le a_0+a_0^2\le 2a_0\min W$.
Ao sair da janela o termo é favorável. Logo
$\Gamma W\ge (D-2a_0)W$ e $\Gamma^{-1}W\le W/(D-2a_0)$.

Para o outro termo, denote por $U_t$ o semigrupo dos saltos pequenos
na reta. O §3 dá
$$
 J|e^{-t\Gamma}K_Lu_t|\le
 e^{-tD} U_t(H*J|u_t|)=e^{-tD} H*(U_t J|u_t|).
$$
A entrada à direita na convolução por $H$ é não negativa e tem
norma $L^2$ no máximo 1. A comutação decorre dos multiplicadores de
Fourier. Aplicar $T_L$ equivale, em cada $x$, a somar as translações
do mesmo núcleo $H$ sobre os índices efetivos. Por (5) e
Cauchy–Schwarz, obtemos o majorante $313e^{-tD}$.
Todas as desigualdades pontuais são quase em toda parte. A integração
em $t$ pode também ser justificada contra testes positivos de $L^2$.
Assim, para todo $u$ da bola unitária da projeção,
$$
 T_L|u|(x)
 \le M_T\frac{T_L W(x)}{D-2a_0}+\frac{313}{D}.
$$
Usando (4), segue $M_T\le313/1{,}42$. De fato, se fosse maior, a
diferença entre $M_T W(x)$ e o majorante seria uniformemente
positiva, contradizendo a definição do supremo já que $W\le1$.

## 5. Barreira logarítmica na borda

Ponha $b(x)=\min(x,L-x)$ e
$$
 w(x)=
 \begin{cases}
 1,&b(x)\ge a_0,\\
 \sqrt{D/(D+\log(a_0/b(x)))},&0<b(x)<a_0,\\
 0,&x\notin(0,L).
 \end{cases}
$$
Esta função tem variação limitada. Provaremos
$$
 \Gamma w\ge D-\beta,\qquad
 \beta=2a_0+(1+a_0)/(2D)<0{,}064.                            \tag{7}
$$
Onde $w=1$ todos os saltos são favoráveis. Junto à ponta esquerda,
$0<x<a_0$, não há interferência da direita. Para $s<x$,
$w(x-s)\le w(x)$ e $w(x+s)-w(x)\le s/(2Dx)$, pela derivada
$w'(y)\le 1/(2Dy)$ até o corte e zero logo depois.
O custo desses saltos é no máximo $(1+a_0)/(4D)$, pois
$\int_0^x sG(s)ds\le (x+x^2)/2$.
Para $x<s<a_0$, substitua $G(s)$ por $1/(2s)$ em
$G(s)(2w(x)-w(x+s))$ ao custo de $2a_0$.
De fato $|G(s)-1/(2s)|\le1$ pela cota superior anterior e
$G(s)\ge e^{-s/2}/(2s)$. Além disso,
$w(x+s)\le w(s)+x/(2Ds)$, cuja substituição custa no máximo
$\int_x^{a_0}x/(4Ds^2)\,ds\le1/(4D)$. Com $\ell=\log(a_0/x)$
fica a identidade
$$
 (D+\ell)w(x)-\tfrac12\int_x^{a_0}w(s)\frac{ds}{s}
 =\sqrt{D(D+\ell)}-\sqrt D(\sqrt{D+\ell}-\sqrt D)=D .
$$
A soma dos custos é menor que $\beta$. Por reflexão vale (7) na
outra ponta.

Voltando a (6), temos
$|(T_L+K_L)u_t|\le M_T W+129\le 313/1{,}42+129$.
A positividade de $\Gamma^{-1}$ e (7) dão
$$
 |u(x)|\le\frac{313/1{,}42+129}{7{,}96-0{,}064}w(x)<45w(x)
 \quad\text{quase em toda parte}.                            \tag{8}
$$
Trata-se de controle de toda a projeção. Não é preciso multiplicar
a cota pela dimensão do subespaço.

Se $L+h\le B$ e $0<v<h\le2^{-500}$, a parte de núcleo $k$
do cruzado $C^*u(v)$ tem módulo $\le129$. A parte aritmética custa
no máximo $45\cdot8{,}321$, aplicando (4) em $x=L+v$.
A parte de saltos abaixo de $a_0$ custa no máximo
$$
 45\int_0^{a_0}(1+1/(2(y+v)))\,w(L-y)\,dy
 \le45\big[a_0+\tfrac12+\sqrt{D(D+\log(a_0/v))}-D\big] .
$$
Separamos a integral singular em $y<v$ e $y\ge v$.
Como $\sqrt{D(D+s)}-D\le\sqrt{Ds}$, segue
$|C^*u(v)|\le 600+45\sqrt{8\log(1/v)}$.
Minkowski e a integral de $\log(1/v)$ em $(0,h)$ resultam em
$$
 \|\mathsf P_{r_0} C\|^2
 \le h\big(45\sqrt{8(1+\log(1/h))}+600\big)^2.                \tag{9}
$$

## 6. Perda absoluta em largura

Considere $3{,}22\le L<L+h\le B=3{,}39$ e ponha
$x=\log(1/h)\ge2^{22}$. Os deslocamentos distintos são
separados por mais de $1/29$, e $h<2^{-500}$. Pela ortogonalidade
das saídas de $C$ das reflexões aritméticas,
$$
 \|C\|\le\pi/2+\sqrt{Bh}(1+2\cosh(B/2))
       +\left(\sum_{0<d_i<B}\kappa_i^2\right)^{1/2}<4.
$$
Divida $f=u+v$ pela projeção $\mathsf P_{r_0}$ e seu complemento.
No bloco de $v$ reserve $r_0/2$ e cobre pelo cruzado com a faixa
nova $2\cdot4^2/r_0=4096$ vezes a norma ao quadrado de $g$.
A faixa tem piso $x-7$ por [SYMBOL, §3](../NUMERIA_V186_M194/SYMBOL.md).
Reserve nela 1. Restam $x-4104$ para absorver o cruzado de $u$.
Por (9) a perda no bloco de $u$ é no máximo
$$
 h\,\frac{(45\sqrt{8(1+x)}+600)^2}{x-4104}<2^{14}h .
$$
O quociente é decrescente, como se vê dividindo por $x$ acima e
abaixo. A desigualdade estrita na extremidade é verificada em Arb.
As três reservas deixam, em conjunto,
$$
 A_{L+h}[f\oplus g]\ge
 (\lambda(L)-2^{14}h)\|u\|^2+
 2^{-8}\|v\|^2+\|g\|^2 .
$$
Em particular $\min(\lambda(L+h),2^{-8})\ge
\min(\lambda(L),2^{-8})-2^{14}h$.
Qualquer intervalo de larguras em $[3{,}22,3{,}39]$ tem uma
subdivisão **finita** em passos $\le\exp(-2^{22})$.
Somando a desigualdade anterior obtemos (1) por telescopia,
sem pagar novamente uma perda fixa por passo. A subdivisão
justifica a estimativa analítica e não é uma malha de matrizes
a calcular. O fundo truncado é não crescente por inclusão de
suportes e portanto Lipschitz com a constante exibida. Essa
regularidade não exclui um eventual cruzamento do zero.
