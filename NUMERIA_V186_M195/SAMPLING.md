# Amostragem de zeros e escala dos passos

A estimativa forte não funciona como lei global com o passo da
M194. Perguntamos em que escala ela se tornaria uma caracterização
do problema. Denote por $\lambda(L)$ o fundo da forma física em
largura total $L$ e ponha $L_0=33/10$. Demonstraremos que **sob RH**,
para cada $\beta>7/4$ existe $D_\beta>0$ tal que
$$
 \lambda(L)\ge \exp(-D_\beta L e^{\beta L}),\qquad L\ge L_0. \tag{1}
$$
Junto com o majorante incondicional de
[UNIFORM_EXTENSION](UNIFORM_EXTENSION.md), isso dá, sob a mesma hipótese,
$$
 1\le\liminf_{L\to\infty}\frac{\log\log(1/\lambda(L))}{L}
 \le\limsup_{L\to\infty}\frac{\log\log(1/\lambda(L))}{L}\le7/4.
$$
As seções 1 e 2 são condicionais. Nenhuma das montagens matriciais
utiliza esses resultados.

## 1. Amostragem em intervalos móveis, com multiplicidade

Assuma RH. Fixe $0<d<2/(7\pi)$. Para $T$ suficientemente grande,
em **cada** intervalo $J=[X,X+T]$, $X\ge0$, existem pelo menos
$dT\log T$ ordenadas distintas mutuamente separadas por
$c_d/\log T$, com $c_d>0$. A mesma conclusão nos intervalos negativos
refletidos segue por conjugação. Não supomos simplicidade nem um
limite para o maior vão entre ordenadas.

Escreva $Y=\log(2+X+T)$. Pela fórmula de Riemann–von Mangoldt,
o número total $N_J$ com multiplicidades satisfaz
$N_J\ge (1/(2\pi)-o(1))TY$, uniformemente em $X$. De fato,
a integral de $\log(2+t)$ em $J$ difere de $TY$ por $O(T)$,
a troca para $\log(t/(2\pi))$ também custa $O(T)$ e o erro de
contagem nos extremos é $O(Y)$. As escolhas de extremidade aberta
ou fechada são irrelevantes para este limite.

Fixe $0<\theta<1$, $b=\theta\log T$. Considere o retângulo de
norma um e largura $b$ centrado em zero, modulado por $e^{-itx}$.
A fórmula explícita para retângulos justificada na
[M194](../NUMERIA_V186_M194/EXTENSION.md) dá
$$
 W(t)=\sum_\gamma b\,\operatorname{sinc}^2(b(t-\gamma)/2)
 = A(t)-2\Re D_b(t)+B(t),
$$
onde $\operatorname{sinc} u=\sin(u)/u$, com valor 1 em zero,
$A$ é a parcela arquimediana, $B$ o polo e
$$
 D_b(t)=\sum_{2\le q\le e^b}
 \frac{\Lambda(q)}{\sqrt q}(1-\log q/b)e^{it\log q}.
$$
A soma à esquerda é de termos não negativos pela hipótese.
Para $M>0$ fixo e $J'=[X-M/b,X+T+M/b]$ vale
$$
 \int_{J'} W(t)^2\,dt\le (1+\theta^2/6+o(1))TY^2 . \tag{2}
$$

* $\alpha(\xi)=\Re\psi(1/4+i\xi/2)-\log\pi=\log(2+|\xi|)+O(1)$.
  A média contra a densidade espectral transladada do retângulo
  satisfaz $A(t)=\log(2+|t|)+O(1)$, uniformemente para $b\ge1$.
  A diferença de logaritmos é limitada por $\log(2+|\xi-t|)$,
  cuja média é limitada após a mudança $v=b(\xi-t)$.
* Pelas duas integrais de $e^{(\pm1/2-it)x}$ no retângulo,
  $|B(t)|\ll e^{b/2}/(b(1+t^2))$. Sua norma em $L^2$ é $o(\sqrt T)$.
* Se $a_q$ são os coeficientes de $D_b$,
  $\sum a_q^2=(1/12+o(1))b^2$. As potências de expoente pelo
  menos dois custam $O(1)$ pela série convergente dos quadrados.
  Para os primos use $\vartheta(x)=x+o(x)$, o teorema dos números
  primos, e somação parcial com
  $x^{-1}\log x(1-\log x/b)^2$ até $e^b$. A integral principal
  é $\int_0^b u(1-u/b)^2du=b^2/12$ a menos de $O(1)$. O erro é
  $o(b^2)$, separando um intervalo inicial fixo e usando que
  a integral de $x$ vezes o módulo da derivada do peso é $O(b^2)$.
* Fora da diagonal, as integrais das exponenciais de diferença
  são limitadas por $2e^b/|q-q'|$. Usando
  $2|a_q a_{q'}|\le a_q^2+a_{q'}^2$, o custo é
  $O(e^b(1+b)\sum a_q^2)=o(Tb^2)$. Para $D_b^2$ as frequências
  de soma são pelo menos $\log4$, com custo
  $O((\sum|a_q|)^2)=O(e^b\sum a_q^2)=o(Tb^2)$.
  Assim $\|2\Re D_b\|_{2,J'}^2=(1/6+o(1))Tb^2$.
* A integral de $\log(2+|t|)e^{it\log q}$ em $J'$ é
  $O(Y/\log q)$ por integração por partes, usando a variação total.
  Logo o cruzado com $D_b$ custa $O(Y e^{b/2}b)=o(TY^2)$.
  Pela desigualdade de Cauchy–Schwarz o termo $O(1)$ de $A$
  e o polo produzem erros $o(TY^2)$. Isso conclui (2).

Ordene as ordenadas e escolha a primeira ainda livre $x_j$,
reunindo com ela todas as restantes até $x_j+\epsilon/b$, para
$\epsilon>0$ fixo. Denote por $n_j$ a multiplicidade total no grupo.
Em $|t-x_j|\le M/b$, a contribuição desse grupo a $W$ é pelo menos
$bn_j\inf_{0\le u\le\epsilon}\operatorname{sinc}^2((b(t-x_j)-u)/2)$.
O quadrado da soma domina a soma dos quadrados inclusive nas
sobreposições. Assim
$$
 b\,J_{M,\epsilon}\sum_j n_j^2\le\int_{J'}W^2,\qquad
 J_{M,\epsilon}=\int_{-M}^M\inf_{0\le u\le\epsilon}
       \operatorname{sinc}^4((v-u)/2)\,dv.
$$
Quando $\epsilon\downarrow0$ e depois $M\to\infty$, a integral
tende a $4\pi/3$ por continuidade, convergência monótona e Plancherel
da função triangular $(1-|x|)_+$. O número de grupos é ao menos
$N_J^2/\sum n_j^2$. Dividindo por $T\log T$, o limite inferior
uniforme é pelo menos
$$
 \frac{\theta J_{M,\epsilon}}{4\pi^2(1+\theta^2/6)} .
$$
Podemos fixar $\theta<1$ perto de 1, $M$ grande e $\epsilon$ pequeno
antes de escolher $T$, pois o limite das constantes é $2/(7\pi)$.
Os centros dos grupos fornecem os pontos desejados.

## 2. Jensen após subtração de um interpolante

Seja $F=\widehat f$ com $\|f\|_2=1$ e suporte centrado de
comprimento $L$. Podemos supor $W_L[f]\le1$. As parcelas de polo e
translações têm norma conjunta $O((L+1)e^{L/2})$, pela soma trivial
de pesos e pelo teste de Schur. A energia de saltos, cujo símbolo é
pelo menos $\max(0,\log(2|t|))$, fica limitada pela mesma ordem.
Portanto existe $U=\exp(C(L+1)e^{L/2})$ com $C$ absoluto tal que
a massa de Fourier em $[-U,U]$ é pelo menos $1/2$, com medida
$dt/(2\pi)$. Escolha $x$ real com
$|F(x)|\ge\sqrt{\pi/(2U)}$. Podemos trocar $f$ pela reflexão e
supor $x\ge0$.

Fixe $\beta>7/4$ e escolha $d<2/(7\pi)$ com $2d\beta>1/\pi$.
Ponha $T=T_0e^{\beta L}$, $T_0$ suficientemente grande.
No intervalo $(x-T,x+T)$ há nós $y_1,\ldots,y_m$ entre as ordenadas
dos zeros, com $m\asymp T\log T$, separação $\gg1/\log T$, tais que
$$
 \sum_j\log(T/|x-y_j|)\ \ge\ (1/\pi+c)LT \tag{3}
$$
para algum $c>0$. Se $x$ é uma ordenada já temos
$W_L[f]\ge|F(x)|^2$ e podemos encerrar. Para justificar (3),
particione $[-1,1]$ em um número par fixo de intervalos iguais,
com malha suficientemente fina para a soma inferior de
$\log(1/|u|)$ ficar arbitrariamente perto da integral 2.
Transporte por $u\mapsto x+Tu$ e encurte cada intervalo em
uma unidade de cada lado. Se algum deles cruza a origem, divida
ali e descarte pedaços de comprimento menor que $\sqrt T$,
deixando distância 1 da origem nos demais pedaços.
Em cada parte de comprimento $V$ utilize $\lfloor dV\log V\rfloor$
nós da seção 1. A soma dos $V\log V$ relativa a cada intervalo é
seu comprimento original vezes $\log T$ mais $O(T+\sqrt T\log T)$,
uniformemente na divisão, pois $v\log v$ é limitado em $[0,2]$.
As margens de $d$ e da soma inferior dão (3).

Interpole $F$ nesses nós por um polinômio $p$ de grau menor que $m$.
Se a separação é $\eta$, o denominador do termo de índice $j$
em Lagrange é pelo menos $\eta^{m-1}(j-1)!(m-j)!$ em módulo.
Nos pontos do disco $|z-x|\le T$ cada numerador é no máximo
$(2T)^{m-1}$. Pela fórmula explícita sob RH,
$\sup_j|F(y_j)|\le\sqrt{W_L[f]}$, logo
$$
 \sup_{|z-x|\le T}|p(z)|\le H\sqrt{W_L[f]},\qquad
 H=\frac{(4T/\eta)^{m-1}}{(m-1)!}\le e^{O(T\log T)} .
$$
Para $G=F-p$, temos
$|G(x+Te^{iu})|\le (\sqrt L+H\sqrt{W_L[f]}) e^{LT|\sin u|/2}$.
A fórmula de Jensen para $G$, usando os zeros $y_j$ e (3), dá
$$
 |F(x)|\le H\sqrt{W_L[f]}
       +(\sqrt L+H\sqrt{W_L[f]})e^{-cLT}.
$$
Se $G(x)=0$ a conclusão é imediata. Eventuais zeros no círculo
são tratados por limite radial. O termo $\sqrt L e^{-cLT}$
é menor que metade do limite inferior escolhido para $|F(x)|$
ao aumentar $T_0$, uniformemente em $L\ge L_0$. Segue (1) porque
$T\log T=O_\beta(Le^{\beta L})$. A prova permite multiplicidades
e as constantes não são usadas como estimativas numéricas.

## 3. Caracterização com passo mais curto

Fixe $\alpha>7/4$. Para $K\ge1$ ponha
$$
 h_K(L)=\min\{\exp(-48(L+1)^2),\,\exp(-K e^{\alpha L})\}.
$$
São equivalentes as seguintes afirmações.

* RH.
* Existe $K$ tal que, para **todo** $L\ge L_0$ em que $A_L$ tenha
  piso positivo, e para $0<t\le1$,
  $\|\mathbf1_{(0,t]}(A_L)C_{L,h_K(L)}\|^2\le2(L+1)^2t^2$.

Para a primeira implicação, sob RH, a prova por semigrupo da
[M194](../NUMERIA_V186_M194/SEMIGROUP.md) com tempo $9/16$
funciona para qualquer $L$ finito ao substituir 45 pela massa efetiva
$2\sum_{\log q<L}\kappa_q+8\sinh(L/2)\ll (L+1)e^{L/2}$.
O último limite usa só a soma de $\log q/\sqrt q$ sobre inteiros.
A estimativa da seção 3 da mesma prova para $C^*$, com o mesmo
controle das massas e integração de $\log^2(1/v)$, dá, para
$P_1=\mathbf1_{(0,1]}(A_L)$ e $x=\log(1/h)$,
$$
 \|P_1C_{L,h}\|^2\le
 \exp\!\big(O((L+1)e^{L/2})-x\big)
 \big(O((L+1)e^{L/2})+x\big)^2 .
$$
As constantes são absolutas. Para $t<\lambda(L)$ a projeção é
nula. Nos demais casos, fixando $7/4<\beta<\alpha$, obtemos
$t^2\ge\exp(-2D_\beta Le^{\beta L})$ por (1).
Como $x\ge K e^{\alpha L}$, basta aumentar $K$ uma única vez para
dominar a cota do cruzado por $2(L+1)^2t^2$ em todo $L\ge L_0$.
De fato, $Le^{(\beta-\alpha)L}$ é limitado e o fator polinomial
em $x$ pode ser absorvido por $e^{x/2}$.

Reciprocamente, parta da M194 e use o argumento espectral e de
Schur de [UNIFORM_EXTENSION](UNIFORM_EXTENSION.md), §§1–2. A identidade
espectral (1) ali se aplica ao próprio cruzado com passo $h_K(L)$.
A cota (2) vale pois $h_K(L)$ é no máximo o passo original. A restrição
do domínio de entrada do cruzado a uma faixa menor preserva a cota
de norma e aumenta o piso elementar da faixa. O passo
$h_K$ depende só de $L$ e de constantes fixas e tem mínimo positivo
em todo compacto. A indução alcança todas as larguras finitas.
Pelo critério da [M194](../NUMERIA_V186_M194/EXTENSION.md), §4,
isso implica RH.

Essa equivalência usa um passo alterado e uma constante existencial.
Com $0<\alpha<1$ a obstrução de UNIFORM_EXTENSION, §4, ainda se aplica.
O [refinamento por pares](SAMPLING_REFINEMENT.md) substitui $7/4$
por $\beta_*=1{,}1922643017850255\ldots$. Continuam em aberto
o intervalo $1\le\alpha\le\beta_*$ e o controle ponderado com o passo original.
