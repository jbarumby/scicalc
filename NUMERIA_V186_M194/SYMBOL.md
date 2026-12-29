# Extensão por uma faixa adjacente e resposta de baixa energia

Usamos a **largura total** $L=2a$ e acrescentamos $h$ à direita.
Uma translação recentra a janela resultante, cuja semilargura é
$a+h/2$. O argumento é físico e não usa uma soma sobre os zeros.

* **Passo demonstrado.** Se $3{,}22\le L\le 3{,}30$ e o piso comum
  demonstrado é $2^{-S}$, $S\ge432$, podemos acrescentar
  $h=2^{-2S-182}$ mantendo piso $2^{-S-1}$. Em particular a M193
  permite $L=3{,}22+2^{-1046}$. O passo é muito pequeno diante
  das extensões numéricas de M194.
* **Limitação demonstrada.** Propagar apenas o piso disponível por
  um teste escalar que usa a norma inteira do cruzado tem alcance
  total finito, mesmo com frações variáveis de reserva.
* **Mecanismo condicional.** Para uma regra explícita de passos sem
  acumulação finita, basta controlar uniformemente uma projeção do
  cruzado ponderada pelas pequenas energias da janela anterior.
  Damos uma versão em termos de projeções espectrais e um teste
  suficiente com matrizes finitas e resíduos. Falta a estimativa
  uniforme. Nenhum indicador global é alterado.

## 1. Operador no intervalo completo

Na reta, a função é estendida por zero. Escreva
$F_f(t)=\int f(x)e^{itx}\,dx$,
$\alpha(t)=\Re\psi(1/4+it/2)-\log\pi$, $\alpha_0=\alpha(0)$,
$G(u)=e^{-u/2}/(1-e^{-2u})$ para $u>0$ e
$\kappa_q=\log r/\sqrt q$, $d_q=\log q$ para $q=r^j$, com $r$
primo e $j\ge1$. O produto interno é antilinear no primeiro fator.
Na janela $[0,L]$, $A_L$ denota o operador da forma

$$
\begin{aligned}
A_L[f]&=\alpha_0\|f\|^2+\mathcal E[f]
 -2\sum_{d_q<L}\kappa_q\Re\langle f,f(\cdot+d_q)\rangle \\
&\qquad+\int_0^L\int_0^L
 2\cosh((x-y)/2)\overline{f(x)}f(y)\,dy\,dx,\\
\mathcal E[f]&=\int_0^\infty G(u)\|f(\cdot+u)-f\|^2\,du
=\int_{\mathbb R}(\alpha(t)-\alpha_0)|F_f(t)|^2\,\frac{dt}{2\pi}.
\end{aligned}
$$

A última igualdade segue por Plancherel, Tonelli e a integral da
digama na [auditoria M193](../NUMERIA_V186_M193/AUDIT.md).
O polo se decompõe em $e^{x/2}e^{-y/2}+e^{-x/2}e^{y/2}$.
Após recentrar, a restrição à paridade $p$ produz precisamente
$2(-1)^p|\langle e^{x/2},f\rangle|^2$. A reflexão comuta com
a forma. Assim um piso nas duas paridades implica o menor dos dois
pisos no intervalo completo, e reciprocamente um piso comum se
restringe às duas paridades. O polo e cada translação são limitados
em cada intervalo finito.

Usaremos duas estimativas elementares. Na série da digama cada termo
da diferença é positivo para $t\ne0$ e cresce com $|t|$. A função
$x\mapsto y^2/(x(x^2+y^2))$ é decrescente para $x>0$ e $y=|t|/2$.
A comparação com a integral de $1/4$ a infinito fornece

$$
\alpha(t)-\alpha_0
=\sum_{k\ge0}\frac{y^2}{(k+1/4)((k+1/4)^2+y^2)}
\ \ge\ \tfrac12\log(1+4t^2)\ \ge\ \log(2|t|).
$$

Além disso $-6<\alpha_0<0$, pela fórmula
$\psi(1/4)=-\gamma-\pi/2-3\log 2$. O domínio de forma é
o da norma logarítmica da S37. O mergulho desse domínio em
$L^2([0,L])$ é compacto. De fato, a massa acima de $T$ de um
conjunto limitado na norma de forma tende uniformemente a zero pela
cota anterior. A transformada restrita a $[-T,T]$ a partir de
$[0,L]$ é Hilbert–Schmidt. Com a inversa de Fourier, isso aproxima
o mergulho por operadores compactos. Em particular $A_L$ tem
resolvente compacto. As projeções espectrais abaixo de um nível
finito têm posto finito.

## 2. Cruzado exato na junção

Se $f$ ocupa $[0,L]$ e $g$ ocupa $[L,L+h]$ em coordenada $v=x-L$,
a forma na união é

$$
A_L[f]+2\Re\langle f,Cg\rangle+A_h[g].
$$

Em coordenada $u=L-x$ na parte velha, para $0<u<L$,

$$
(Cg)(L-u)=
\int_0^h \big[2\cosh((u+v)/2)-G(u+v)\big]g(v)\,dv
-\sum_{d_q<L+h}\kappa_q\,\mathbf1_{0<d_q-u<h}g(d_q-u).
$$

Cada potência aparece uma vez neste cruzado. O adjunto já está
incluído no fator $2\Re$. Para o contato de 27, se $L<\log 27$,
a faixa de contato junto ao extremo esquerdo da parte velha começa
apenas quando $L+h>\log 27$, com peso $\log 3/\sqrt{27}$.
O valor na igualdade não afeta a integral.

A estimativa $G(z)\le 1+1/(2z)$ decorre de $e^{2z}-1\ge2z$.
O operador de Carleman de núcleo $1/(u+v)$ no semieixo tem norma
no máximo $\pi$ em $L^2$ e $\pi\sqrt2$ em $L^4$. Para ver as duas
cotas, escreva sua ação como $\int_0^\infty g(us)/(1+s)\,ds$ e use
Minkowski e $\int_0^\infty s^{-1/p}/(1+s)\,ds=\pi/\sin(\pi/p)$.
Restringir entrada e saída só pode reduzir essas cotas. Logo

$$
\|C\|\le c(L,h)=\frac{\pi}{2}
  +\sqrt{Lh}\big(1+2\cosh((L+h)/2)\big)+B(L,h).
$$

Sempre podemos tomar $B=\sum_{d_q<L+h}\kappa_q$. Se os intervalos
$(d_q-h,d_q)$ são disjuntos, as saídas das reflexões parciais são
ortogonais. Nesse caso podemos tomar
$B=(\sum_{d_q<L+h}\kappa_q^2)^{1/2}$.

**Domínio na junção.** Trunque $\mathcal E$ a $u\ge\varepsilon>0$.
A identidade dos blocos então vale para quaisquer dois vetores
$L^2$. O módulo do cruzado arquimediano truncado é limitado por
$(\pi/2+\sqrt{Lh})\|f\|\|g\|$, inclusive ao substituir os vetores
pelos seus módulos. Assim a integral cruzada converge absolutamente.
Por convergência monótona, a energia na união é finita se e somente
se a soma das energias separadas é finita. Isso justifica a soma
direta de domínios sem uma condição pontual na junção.

## 3. Diagonal da faixa nova

Para $0<h<\log 2$ não há translações internas. Na energia de saltos
os deslocamentos $u\ge h$ contribuem $2\|g\|^2\int_h^\infty G(u)du$.
Os autovalores não nulos do polo são $h\pm2\sinh(h/2)$, como se vê
usando as partes par e ímpar da exponencial na faixa centrada.
Portanto

$$
\begin{aligned}
A_h &\succeq d(h) I,\\
d(h)&=\alpha_0+2\operatorname{atanh}(e^{-h/2})
     +2\arctan(e^{-h/2})+h-2\sinh(h/2)\\
&\ge \log(1/h)-7 .
\end{aligned}
$$

Usamos $2\operatorname{atanh}(e^{-h/2})=\log\coth(h/4)\ge\log(4/h)$.
Como controle das escalas, $d(0{,}02)>1{,}4869$,
$d(0{,}06)>0{,}3683$ e $d(0{,}08)>0{,}0707$.
São pisos da faixa isolada. O sinal do Schur depende também de $C$.

## 4. Limite de uma propagação por duas constantes

A singularidade arquimediana dá $\|C\|\ge\pi/2$ por menor que seja
$h>0$. Tome em cada lado da junção a função de norma um

$$
j_\varepsilon(u)=
\frac{\mathbf1_{[\varepsilon^2,\varepsilon]}(u)}
     {\sqrt{u\log(1/\varepsilon)}} .
$$

Escolha $\varepsilon<\min(L,h,(\log2)/2,1)$. Os cruzados primos
são nulos, e o polo e a diferença $G(u+v)-1/(2(u+v))$, limitada
perto de zero, contribuem $o(1)$ pois
$\|j_\varepsilon\|_1\to0$. Sob $u=e^s,v=e^t$ o cruzado restante,
em módulo, é a integral de $1/(4\cosh((s-t)/2))$ no quadrado
de lado $\log(1/\varepsilon)$ dividida por esse lado. O limite
é a integral desse núcleo de diferença na reta, $\pi/2$.

Em sentido oposto, o melhor piso $\lambda(h)=\inf\sigma(A_h)$
satisfaz

$$
\lambda(h)\le 12+\max(0,\log(1/h)).
$$

Para $h\le1$, use a constante normalizada. Sua energia é
$2h^{-1}\int_0^h u G(u)du+2\int_h^\infty G(u)du$.
A primeira parcela é no máximo $1+h$ e a segunda é no máximo
$\log(5/h)+\pi/2$ por $\coth(h/4)\le1+4/h$.
O polo contribui no máximo $2h\cosh(h/2)<3$, a parcela prima
é não positiva e $\alpha_0<0$. Para $h>1$, use o mesmo vetor em
um subintervalo unitário.

Suponha que um procedimento **só propague o piso declarado**
$\delta_k>0$ da janela atual. Ele usa $b_k\le\lambda(h_k)$ para a
nova faixa e $c_k\ge\|C_k\|$ para o cruzado. Se o próximo piso
$\delta_{k+1}>0$ vem exclusivamente do menor autovalor de

$$
\begin{pmatrix}\delta_k&-c_k\\-c_k&b_k\end{pmatrix},
$$

então $\Delta_k=\delta_k-\delta_{k+1}>0$ e
$\Delta_k(b_k-\delta_{k+1})\ge\pi^2/4$. Para
$\delta_0\le2^{-432}$ isso força $h_k<1$ e

$$
 h_k\le \exp\big(12-\pi^2/(4\Delta_k)\big),\qquad
 \sum_k h_k\le \exp\big(12-\pi^2/(4\delta_0)\big).
$$

A segunda desigualdade usa $\sum_k\Delta_k\le\delta_0$ e o crescimento
de $e^{-\pi^2/(4x)}/x$ para $0<x<\pi^2/4$. Esta obstrução diz respeito
ao teste escalar especificado. Em nenhum passo usamos $\delta_k$
como majorante do fundo espectral da janela velha. Recalcular um
piso mais forte ou distinguir direções altera o procedimento.

## 5. Separar o cruzado de baixa energia

Suponha conhecido $A_L\succeq\delta I$ com $0<\delta\le1$.
Seja $P=\mathbf1_{(0,1)}(A_L)$ e ponha

$$
 b_{\rm low}(L,h)=\|P A_L^{-1/2} C\|^2 .
$$

O outro bloco do resolvente tem norma no máximo 1. Por ortogonalidade

$$
 \|A_L^{-1/2}C\|^2\le b_{\rm low}(L,h)+c(L,h)^2 .
$$

O Schur da faixa é $A_h-C^*A_L^{-1}C$. Para preservar um piso
explícito no espaço completo, Young dá

$$
 A_{L+h}[f\oplus g]\ \ge\
 \tfrac12\delta\|f\|^2+
 \big[d(h)-2b_{\rm low}(L,h)-2c(L,h)^2\big]\|g\|^2 .
 \tag{1}
$$

A diferença em relação ao teste anterior é que a norma de Carleman
pode permanecer grande em vetores de energia alta sem incorrer no
fator $1/\delta$.

### Um controle incondicional da projeção em $L^4$

Ponha
$K=2\sum_{d_q<L}\kappa_q+4\sinh(L/2)$.
Esse número limita as massas de linha do valor absoluto das
translações e do polo. Para o polo integramos
$2\cosh((x-y)/2)$ em $0<y<L$ e o máximo fica nos extremos.
Escolha $T\ge1$ tal que

$$
 D=\log(2T)\ge (8/3)(1-\alpha_0+K).
$$

Provaremos que, simultaneamente para todo $u\in\operatorname{ran}P$
real de norma um,

$$
 \|u\|_4^4\le 4T/\pi . \tag{2}
$$

Se $P=0$ o controle do cruzado é imediato. Caso contrário, para
$M>0$ defina
$g_M(s)=s\min(s^2,M^2)$, $v_M(s)=s\min(|s|,M)$ e
$J_M(s)=\int_0^s g_M(t)dt$. Maximize
$\int_0^L J_M(u(x))dx$ na esfera unitária real da imagem de $P$.
Há máximo pela dimensão finita e pela continuidade em $L^2$,
pois $g_M$ é Lipschitz e se anula em zero. No maximizador $u_M$
a equação do multiplicador de Lagrange dá

$$
 P g_M(u_M)=\|v_M(u_M)\|_2^2 u_M .
$$

Com efeito $s g_M(s)=v_M(s)^2$. Como $A_L u_M$ pertence à mesma
imagem, $\langle A_L u_M,g_M(u_M)\rangle\le\|v_M(u_M)\|_2^2$.
Não exigimos que $u_M$ seja um autovetor. A projeção por $P$
preserva a realidade porque a forma comuta com a conjugação.

As composições com $g_M,v_M$ pertencem ao domínio de forma, por
Lipschitz na energia de saltos. A desigualdade
$g'_M\ge(3/4)(v'_M)^2$ quase em toda parte e Cauchy–Schwarz
dão $(s-t)(g_M(s)-g_M(t))\ge(3/4)(v_M(s)-v_M(t))^2$.
Para os termos limitados, use a simetria do núcleo em valor absoluto
e a desigualdade

$$
 a g_M(b)+b g_M(a)\le a g_M(a)+b g_M(b)\qquad(a,b\ge0),
$$

que decorre da monotonicidade de $g_M$ e vale também sob as medidas
dos pares de translações. Logo, escrevendo $v=v_M(u_M)$,

$$
 (3/4)\mathcal E[v]\le (1-\alpha_0+K)\|v\|_2^2 .
$$

Por outro lado, $\|v\|_1\le\|u_M\|_2^2=1$. A cota espectral da
seção 1 e $|F_v|\le\|v\|_1$ dão
$\mathcal E[v]\ge D(\|v\|_2^2-T/\pi)$. Consequentemente
$\|v\|_2^2\le 2T/\pi$. Para qualquer $u$ da esfera,
$\int J_M(u)\le \int J_M(u_M)\le\frac12\|v\|_2^2\le T/\pi$.
Faça $M\to\infty$ por convergência monótona, com
$J_M(s)\uparrow |s|^4/4$, obtendo (2). O argumento evita supor a
regularidade que está sendo provada.

Para $L\ge h$, a estimativa de Carleman em $L^4$, as reflexões e
o limite de massa do polo fornecem

$$
 \|C^*\|_{4\to4}\le
 c_4=\frac{\pi}{\sqrt 2}+L+\sum_{d_q<L+h}\kappa_q+
 4\sinh((L+h)/2).
$$

Aqui o núcleo constante 1 custa $h^{1/4}L^{3/4}\le L$ e o polo é
uma restrição de convolução com núcleo truncado a $[0,L+h]$.
Na saída $\|w\|_2\le h^{1/4}\|w\|_4$. Aplicando (2) ao adjunto
de $P A_L^{-1/2}C$ concluímos

$$
 b_{\rm low}(L,h)\le
 \delta^{-1}c_4^2\sqrt{4T/\pi}\,\sqrt h . \tag{3}
$$

Basta usar vetores reais em (3), pois o operador de $L^2$ em $L^2$
preserva a realidade e a norma quadrática se soma nas partes real
e imaginária.

### Passo efetivo a partir da M193

Para $3{,}22\le L\le3{,}30$ e $0<h\le2^{-1046}$ temos $L+h<3{,}31$
e $e^{3{,}31}<28$. Há no máximo 15 potências primas, até 27.
Cada peso é no máximo $\max_{x\ge1}\log(x)/\sqrt{x}=2/e<3/4$.
Com $4\sinh(3{,}31/2)<11$, temos $K<34$ e $c_4<32$. Podemos tomar
$T=2^{160}$ porque $161\log 2>(8/3)\,41$. Ainda $c(L,h)<14$
pela cota com a soma simples da seção 2. Se $\delta=2^{-S}$,
$S\ge432$, (3) dá

$$
 b_{\rm low}(L,h)\le 2^{S+91}\sqrt h .
$$

Escolhendo $h=2^{-2S-182}$, obtemos $b_{\rm low}\le1$ e
$d(h)\ge1046\log 2-7>700$. Por (1) o piso da nova janela é
pelo menos $2^{-S-1}$. Para $S=432$, a base é a
[M193](../NUMERIA_V186_M193/PROOF.md) em largura $3{,}22$ e o
acréscimo na **semilargura** é $2^{-1047}$. Para o
piso comum $2^{-484}$ em $1{,}65$, o acréscimo na semilargura por
este argumento é $2^{-1151}$. A [prova por semigrupo](SEMIGROUP.md)
melhora o acréscimo para $2^{-587}$ sob a mesma premissa. A soma dos passos dessa receita
com $S$ aumentado de uma unidade por etapa é finita. Por isso
examinamos outra condição a seguir.

## 6. Um alvo uniforme sem acumulação em largura finita

Fixe $L\ge 3{,}22$ e escolha

$$
 h(L)=\exp(-48(L+1)^2).
$$

Primeiro, temos incondicionalmente $c(L,h)\le3(L+1)$. Para
inteiros distintos $q<q'<e^{L+h}$,
$\log(q'/q)\ge 1/q'>e^{-(L+h)}>h$. As reflexões são disjuntas.
Com $\Lambda$ a função de von Mangoldt e $n=\lfloor e^{L+h}\rfloor$,
a identidade $\sum_{q\le n}\Lambda(q)\lfloor n/q\rfloor=\log(n!)$
segue da fatoração dos inteiros até $n$. Usando
$\lfloor n/q\rfloor\ge n/(2q)$, resulta

$$
 \sum_{d_q<L+h}\kappa_q^2
 \le(\log n)\sum_{q\le n}\frac{\Lambda(q)}q
 \le2(\log n)^2\le2(L+1)^2 .
$$

Além disso $\sqrt{Lh}(1+2\cosh((L+h)/2))\le
3\sqrt{Lh}\exp((L+1)/2)<1$ pela escolha de $h$.
A cota da seção 2 prova a afirmação.

**Hipótese ainda aberta.** Sempre que a janela de largura $L$ já
tenha piso positivo, demonstrar, para o cruzado acima, que

$$
 \|P A_L^{-1/2} C_{L,h(L)}\|^2\le4(L+1)^2 . \tag{4}
$$

Então (1) deixaria na faixa nova pelo menos
$22(L+1)^2-7>1$, e na janela velha metade do piso declarado,
tomado no máximo 1. Inicie em $L_0=3{,}22$ e defina
$L_{k+1}=L_k+h(L_k)$. A hipótese usa apenas o operador velho
positivo e o cruzado físico explícito. Não se supõe a positividade
do operador aumentado para estabelecer a etapa. Se os $L_k$ fossem
limitados por $L_*$, todos os passos seriam pelo menos
$\exp(-48(L_*+1)^2)>0$, uma contradição. Assim (4), se provada
uniformemente, bastaria para alcançar toda largura finita por
indução e restrição. O piso pode diminuir a cada passo.

Uma forma suficiente de atacar (4) evita a inversa. Para
$P_t=\mathbf1_{(0,t]}(A_L)$ e $0<t\le1$ bastaria

$$
 \|P_t C\|^2\le 2(L+1)^2 t^2 .
$$

De fato $\lambda^{-1}=1+\int_\lambda^1 t^{-2}dt$
para $0<\lambda<1$. Aplicando a identidade a cada componente
espectral de $Cg$, o termo de extremidade e a integral custam
cada um no máximo $2(L+1)^2\|g\|^2$. A estimativa (3) ainda perde
o inverso do menor piso e sua constante depende de $K$. Ela não
prova (4) para uma sequência ilimitada.

## 7. Teste matricial alternativo para uma etapa

Há uma via de verificação sem calcular as autofunções exatas.
Seja $E$ uma síntese ortonormal finita de vetores no domínio do
operador em $[0,L]$, $Q=I-EE^*$ e $T_Q$ a restrição de forma à
cauda. Suponha $T_Q\succeq dI$ com $d>0$. Escolha qualquer
levantamento $X$ com colunas na cauda e no domínio do operador.
Defina

$$
 F=E-X,\qquad R=Q A_L F,\qquad
 M=F^*A_L F-R^*R/d,\qquad
 J=(F-R/d)^* C .
$$

Se for possível certificar $M\succ0$ e $JJ^*\preceq\nu M$, então

$$
 \|A_L^{-1/2} C\|^2\le c(L,h)^2/d+\nu .
$$

De fato, no supremo variacional de
$2\Re\langle f,Cg\rangle-A_L[f]$ escreva $f=Fx+z$ com $z\in Q$.
O supremo na cauda custa no máximo $\|QCg-Rx\|^2/d$.
Expanda esse único quadrado e depois maximize em $x$.
O resultado é limitado por
$\|QCg\|^2/d+\|M^{-1/2}Jg\|^2$. Isso prova a desigualdade e fixa
o sinal do cruzado residual. $M$ pode ser verificada por Cholesky
dirigida e o segundo teste envolve somente um Gram de ordem finita.
Se $Z$ aproxima $J^*$ com erro em norma no máximo $\epsilon$, pode-se
usar $JJ^*\preceq(1+y)Z^*Z+(1+1/y)\epsilon^2I$ para $y>0$.
Esta estimativa substitui a cota do resolvente em (1).
Ela não se soma ao custo já usado naquela equação.

Por exemplo, com $E$ formado pelos polinômios de graus $0,\ldots,N-1$
na janela toda, um piso explícito de cauda é

$$
 d_N(T)=\alpha(T)-K-(\alpha(T)-\alpha_0)
 \min\!\left(1,\frac{LT}{\pi}\frac{(LT/2)^{2N}}{(N!)^2}\right).
$$

Subtraia da exponencial seu polinômio de Taylor de ordem $N-1$
no centro da janela. Para $|t|\le T$ o resto em módulo é no máximo
$(LT/2)^N/N!$ pela fórmula integral na reta. A ortogonalidade, a
desigualdade de Cauchy–Schwarz e Plancherel dão o limite indicado
para a massa na banda. Fora dela usa-se $\alpha(t)\ge\alpha(T)$.
Em qualquer largura fixa, escolher primeiro $T$ grande e depois $N$
grande dá um $d>0$. Obter um controle de $R$ e do Gram que
acompanhe as direções de pequena energia **uniformemente** continua
sendo o obstáculo desse teste. Não se infere fechamento global de
uma coleção finita de verificações.
