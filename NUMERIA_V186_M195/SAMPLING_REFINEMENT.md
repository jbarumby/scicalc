# M195 · Refinamento condicional da amostragem por pares

**Hipótese nesta nota.** As estimativas de amostragem e de piso
dos §§1–5 usam RH. O cálculo das constantes do teste e a implicação
da regra forte para RH independem dela. Nenhuma conclusão aqui
é usada como premissa nos certificados de janelas finitas.

A seguir substituímos a estimativa do §1 de [SAMPLING](SAMPLING.md)
por uma contagem de pares com um teste explícito. O limiar suficiente
$7/4$ cai para
$$
 \beta_* = 1{,}1922643017850255\ldots .
$$
A definição exata aparece no §1. O resultado é uma desigualdade
para **todo** $\beta>\beta_*$, sem incluir o extremo. Permanecem
válidos os argumentos independentes de [UNIFORM_EXTENSION](UNIFORM_EXTENSION.md),
inclusive a impossibilidade do expoente 2 na regra de extensão
com passo $\exp(-48(L+1)^2)$.

## 1. Teste e constantes

Tomamos a transformada $\widehat g(v)=\int g(u)e^{ivu}du$.
Sejam $a=11/2$ e
$$
\begin{aligned}
 P(s)&=233659261+736028722s+2562208275s^2\\
     &\quad +595537316s^3+7089465020s^4,\\
 R(u)&=(1-u^2)P(u^2)e^{-au^2},\qquad
 k(u)=\sqrt{\max(0,R(u))}.
\end{aligned}
$$
O parâmetro $a$ nesta fórmula é gaussiano. A largura física sob
investigação é $L$. O teste foi escolhido para ter $R\le0$ fora
de $[-1,1]$ e transformada não negativa. Com $z=v^2/22$,
$$
 \widehat R(v)=128\sqrt{\pi/a}\ e^{-z}
               (z-2)^2(z-29/4)^2(11005z+11423)\ \ge0 .      \tag{1}
$$
De fato, seja $Q(s)=(1-s)P(s)=\sum_{j=0}^5 q_j s^j$.
A transformada de $u^{2j}e^{-au^2}$ vem de $(-1)^j$ vezes a
derivada de ordem $2j$ da transformada gaussiana.
Após retirar $\sqrt{\pi/a}\ e^{-z}$, o coeficiente de $z^l$
nessa transformada, para $0\le l\le j$, é
$$
 \frac{(-1)^l4^l(2j)!}{22^j(j-l)!(2l)!}.
$$
Somando com pesos $q_j$ obtemos a identidade racional (1).
Não é preciso supor que $\widehat k$ tenha sinal fixo.

Defina
$$
 H=\widehat R(0),\qquad
 c_0=\frac{R(0)}{H},\quad
 c_1=\frac{2}{H}\int_0^1uR(u)\,du,\quad
 \nu=\frac{3-c_0-c_1}{2},\qquad \beta_*=\frac1{\nu}.
$$
Com $s=u^2$ e integração por partes, fica
$$
 c_1=H^{-1}\sum_{j=0}^5 q_j \frac{j!}{a^{j+1}}
             \left(1-e^{-a}\sum_{l=0}^j\frac{a^l}{l!}\right).
$$
Em particular $c_0\simeq1{,}005688$, $c_1\simeq0{,}316832$ e
$0{,}83874020<\nu<0{,}83874021$. Verificamos os sinais e margens
usados abaixo com inteiros e Arb no fim da nota. O argumento usa
só este teste explícito, sem reivindicar sua otimalidade.

## 2. Identidade e segundo momento em intervalos móveis

Considere $J=[X,X+T]$, com $X\ge0$ e $T\to\infty$. Ponha
$Y=\log(2+X+T)$, $b=\theta\log T$ com $0<\theta<1$ fixo.
As constantes implícitas a seguir podem depender do teste e de
$\theta$, mas são uniformes em $X$. Escreva $K=\widehat k$. Vale
$$
 |K(s)|\ll (1+|s|)^{-3/2},\qquad s\in\mathbb R.              \tag{2}
$$
Com efeito $k$ é suave no interior de $[-1,1]$ e a uma distância $d$
dos extremos as derivadas de ordens 0, 1 e 2 são $O(d^{1/2})$,
$O(d^{-1/2})$ e $O(d^{-3/2})$, respectivamente. Para $|s|\ge2$
retire camadas de espessura $1/|s|$ e integre duas vezes por partes
na região central. As camadas, os termos de borda e o resto são
todos $O(|s|^{-3/2})$.

Sob RH, sejam $\gamma$ as ordenadas reais dos zeros, sempre com
multiplicidades. Considere a função real
$$
 W(t)=\sum_\gamma b K(b(t-\gamma)),\qquad
 f_t(x)=k(x/b)e^{-itx}.
$$
O sinal de $W$ não é pressuposto. Pela fórmula explícita polarizada,
$$
\begin{aligned}
 W(t)&=A(t)-2\Re D_b(t)+B(t),\\
 A(t)&=\int_{\mathbb R}\alpha(\xi)b K(b(\xi-t))\frac{d\xi}{2\pi},\\
 D_b(t)&=\sum_{q\le e^b}\frac{\Lambda(q)}{\sqrt q}
                     k(\log q/b)e^{it\log q},\\
 B(t)&=\widehat f_t(i/2)+\widehat f_t(-i/2).
\end{aligned}                                                \tag{3}
$$
Aqui $\alpha(\xi)=\Re\psi(1/4+i\xi/2)-\log\pi$ e $\Lambda$ denota
a função de von Mangoldt. Para justificar (3), use em uma janela
fixa para cada $b$ a identidade de formas de M194 para $f_t$ e um
mollificador real par de integral um, não negativo e de suporte
tendendo à origem. Polarize com a convenção linear em $f_t$.
A fórmula completa segue das duas paridades porque a soma sobre
$\pm\gamma$ anula os respectivos termos mistos. A estimativa (2)
dá pertinência ao domínio de forma e integrabilidade absoluta com
o peso $\log(2+|\xi|)$. Também dá convergência absoluta na soma
sobre os zeros, por $O(\log(2+|v|))$ ordenadas em $[v,v+1]$.
A transformada do mollificador é limitada por 1 no eixo real.
Logo há passagem ao limite nas duas partes pela convergência
dominada. No lado físico, a continuidade de $k$, inclusive em
$\pm1$, dá os valores nos deslocamentos assinados e o polo em (3).
A operação de limite não atribui à massa pontual um valor de forma.

Afirmamos que
$$
 \int_J |W(t)|^2dt
 \le H T\left(c_0 Y^2+c_1 b^2+o(Y^2)\right).                \tag{4}
$$
Os detalhes são os seguintes.

* Como $\alpha(\xi)=\log(2+|\xi|)+O(1)$, a inversão de Fourier em
  zero, (2) e a majorante $\log(2+|\xi-t|)$ para a diferença de
  logaritmos dão $A(t)=k(0)\log(2+|t|)+O(1)$ uniformemente em $b\ge1$.
* Plancherel aplicado às duas funções $k(x/b)e^{\pm x/2}$ dá
  $\|B\|_2^2=O(b e^b)=o(T)$.
* Com $a_q$ os coeficientes de $D_b$,
  $$
   \sum a_q^2=b^2\int_0^1 uR(u)\,du+o(b^2).
  $$
  As potências de expoente pelo menos dois custam $O(1)$, pois
  $\sum_p(\log p)^2/(p(p-1))$ converge. Nos primos use
  $\vartheta(x)=x+o(x)$ e somação parcial contra
  $x^{-1}(\log x)R(\log x/b)$ até $e^b$. A integral principal dá a
  expressão indicada, com erro $O(1)$ na ponta inferior. Como $R,R'$
  são limitadas em $[0,1]$, a integral do módulo da derivada do peso
  vezes $x$ é $O(b^2)$. Separar um trecho inicial fixo torna o erro
  de somação $o(b^2)$.
* Nos produtos de frequências diferentes, a integral da exponencial
  de diferença é limitada por $2 e^b/|q-q'|$. A soma desses termos
  custa $O(e^b(1+b)\sum a_q^2)=o(Tb^2)$, usando
  $2|a_q a_{q'}|\le a_q^2+a_{q'}^2$. A integral de $D_b^2$ é
  $O((\sum|a_q|)^2)=O(e^b\sum a_q^2)=o(Tb^2)$, pois as frequências
  de soma são ao menos $\log4$. Logo
  $\int_J |2\Re D_b|^2=2T\sum a_q^2+o(Tb^2)$.
* A integração por partes de $\log(2+t)e^{it\log q}$ em $J$ dá
  $O(Y/\log q)$, inclusive se $X=0$. O cruzado do logaritmo com
  $D_b$ é $O(Ye^{b/2}b)=o(TY^2)$. O polo e o erro limitado em
  $A$ contribuem $o(TY^2)$ por Cauchy–Schwarz.

Isso prova (4).

## 3. De um segundo momento local a um Gram de pares

Para aplicar Plancherel sem pressupor sinal de $K$, restrinja a soma
a $W_J(t)=\sum_{\gamma\in J} b K(b(t-\gamma))$.
Provamos primeiro
$$
 \|W_J-\mathbf1_J W\|_2^2
 \ll Y^2(b^2+b^{-1}\log(2+T))=o(TY^2).                       \tag{5}
$$
Seja $d$ a distância à fronteira de $J$. Dentro de $J$, a diferença
envolve só ordenadas exteriores. A distância de cada uma a $t$ é
pelo menos $d$. Em cada faixa de distâncias $[d+j,d+j+1]$, $j\ge0$,
há $O(Y+\log(2+j))$ termos, por Riemann–von Mangoldt. A estimativa
(2) dá $O(bY)$ para $d\le1$, somando o primeiro trecho diretamente.
Para $1<d\le T$ obtemos
$$
 O\!\left(b^{-1/2}\sum_{j\ge0}
          \frac{Y+\log(2+j)}{(d+j)^{3/2}}\right)
 =O(b^{-1/2}Y/\sqrt d)
$$
por comparação com a integral ou por faixas diádicas, pois
$\log(2+d)\le Y$. Fora de $J$, a diferença envolve só as ordenadas
de $J$, com a mesma estimativa até $d=T$. Para $d>T$ usamos a
contagem total $O(TY)$ e obtemos $O(b^{-1/2}TY d^{-3/2})$.
A integral dos quadrados dá (5). Isto controla o erro mesmo se a
janela começa muito acima de $T$.

Por (4)–(5) e desigualdade triangular,
$\int_\mathbb R |W_J|^2\le H T(c_0Y^2+c_1b^2+o(Y^2))$.
Em sentido contrário, a identidade de Plancherel na soma finita dá
$$
\begin{aligned}
 \int_\mathbb R |W_J(t)|^2dt
 &= 2\pi b\int_\mathbb R k(u)^2
             \left|\sum_{\gamma\in J}e^{ib\gamma u}\right|^2du\\
 &\ge 2\pi b\int_\mathbb R R(u)
             \left|\sum_{\gamma\in J}e^{ib\gamma u}\right|^2du\\
 &= 2\pi b\sum_{\gamma,\gamma'\in J}
                      \widehat R(b(\gamma-\gamma')) .
\end{aligned}                                                \tag{6}
$$
A primeira desigualdade usa $k^2=R_+\ge R$. Todos os termos da
última soma são não negativos por (1). É aqui que se pode descartar
pares de grupos diferentes.

## 4. Multiplicidades e separação uniforme

Escolha $\eta>0$ pequeno e depois $\epsilon>0$ com
$\widehat R(s)\ge H(1-\eta)$ se $|s|\le\epsilon$.
Em $J$, escolha repetidamente a menor ordenada ainda livre $x_j$
e agrupe todas as restantes até $x_j+\epsilon/b$ inclusive.
Os centros têm separação maior que $\epsilon/b$. Cada grupo tem
$n_j\ge1$ elementos com multiplicidade, e os $n_j^2$ pares ordenados
do grupo entram em (6). Escreva
$$
 N=\sum n_j,\quad S=\sum n_j^2,\quad U=\frac{T\log T}{2\pi},
 \quad y=\frac{Y}{\log T}\ge1 .
$$
Pela contagem uniforme de [SAMPLING, §1](SAMPLING.md) e por (6),
$$
 \frac{N}{U}\ge(1-o(1))y,\qquad
 \frac{S}{U}\le
 \frac{c_0 y^2/\theta+c_1\theta+o(y^2)}{1-\eta}.
$$
Seja $m$ o número de grupos. Além de $m\ge N^2/S$, a condição
inteira $n_j\in\{1,2,\ldots\}$ dá $2m\ge3N-S$, pois
$(n_j-1)(n_j-2)\ge0$. Usaremos as duas desigualdades em faixas
distintas para preservar a uniformidade em $y$.

* Se $1\le y\le3/2$, use a segunda. O limite inferior que se obtém
  para $m/U$, com $\theta$ perto de 1 e $\eta$ perto de zero,
  aproxima uniformemente por baixo
  $(3y-c_0y^2-c_1)/2$. Esta função é côncava e seu mínimo é
  $\nu$ em $y=1$, por comparação dos extremos.
* Se $y\ge3/2$, use a primeira. A cota inferior uniforme para $m/U$
  se aproxima por baixo de $(c_0+4c_1/9)^{-1}>0{,}87>\nu$.

Assim, para cada $d<\nu/(2\pi)$, podemos primeiro fixar $\theta<1$
próximo de 1 e $\eta>0$ pequeno, depois $\epsilon>0$, e por fim
$T$ suficientemente grande, de modo que **cada** intervalo $J$
contenha pelo menos $dT\log T$ ordenadas distintas a distâncias
mútuas maiores que $c_d/\log T$ para algum $c_d>0$. A conclusão
em intervalos negativos refletidos segue da simetria. Não se
presume simplicidade ou espaçamento mínimo para o conjunto todo.

## 5. Consequências e alcance

Para qualquer $\beta>\beta_*=1/\nu$ podemos escolher
$d<\nu/(2\pi)$ com $2d\beta>1/\pi$. Essa é precisamente a
margem exigida pelo interpolante de Lagrange e a fórmula de Jensen
em [SAMPLING, §2](SAMPLING.md). Para explicitar a substituição,
o somatório de Jensen sobre os nós separados da seção anterior
pode alcançar $(2d-o(1))T\log T$ com uma margem arbitrariamente
pequena na constante, por somas inferiores para
$\int_{-1}^1\log(1/|u|)\,du=2$. Fixe a malha de modo que essa
margem preserve $2d\beta>1/\pi$. Com $T=T_0e^{\beta L}$, o
somatório domina $(1/\pi+c)LT$ para algum $c>0$. A separação,
o número de nós, o controle do interpolante e a localização do ponto
de valor grande seguem com as mesmas ordens. Em particular
$\beta>1/2$ basta para o termo de localização do ponto.
Dessa forma, **sob RH**,
$$
 \lambda(L)\ge \exp(-D_\beta L e^{\beta L}),\qquad L\ge33/10,
 \quad \beta>\beta_* ,
$$
com $D_\beta$ finito. Junto ao majorante incondicional de
[UNIFORM_EXTENSION, §4](UNIFORM_EXTENSION.md), obtemos sob RH
$$
 1\le\liminf_{L\to\infty}\frac{\log\log(1/\lambda(L))}{L}
 \le\limsup_{L\to\infty}\frac{\log\log(1/\lambda(L))}{L}
 \le\beta_* .
$$
No §3 de SAMPLING basta então tomar $\alpha>\beta_*$ e fixar
$\beta_*<\beta<\alpha$. A caracterização de RH por existência
de $K_0\ge1$ para o controle forte em todos os intervalos antigos
positivos com passo
$$
 h_{K_0}(L)=\min\{e^{-48(L+1)^2},\,\exp(-K_0 e^{\alpha L})\}
$$
vale nessa faixa maior. A recíproca usa só o passo de extensão
da forma e permanece incondicional. Não há caracterização aqui
no intervalo $1\le\alpha\le\beta_*$. O controle ponderado com
o passo original continua aberto.

## 6. Verificação das constantes

[sampling195.py](sampling195.py) verifica (1) por coeficientes racionais e as margens
por Arb em Python 3.12 e python-flint 0.9.0. A comparação de um número
finito de constantes não testa uma hipótese sobre a posição dos zeros.
