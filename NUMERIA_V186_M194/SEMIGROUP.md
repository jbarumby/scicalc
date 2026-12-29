# Extensão local pela regularização do semigrupo

Seja $L=2a$ a **largura total**. Usamos o operador físico $A_L$ e a
decomposição da janela em dois intervalos adjacentes de [SYMBOL.md](SYMBOL.md),
seções 1 a 3. O resultado é a seguinte implicação, para todo inteiro
$432\le S\le484$ e $3{,}22\le L\le3{,}30$,

$$
 A_L\succeq 2^{-S} I
 \quad\Longrightarrow\quad
 A_{L+h}\succeq 2^{-S-1} I,\qquad h=2^{-S-102}.
 \tag{1}
$$

O controle da projeção em $L^\infty$ substitui o de $L^4$ em
[SYMBOL.md](SYMBOL.md), seção 5. O custo do cruzado é contado uma só vez.
Não se exige regularidade pontual prévia dos autovetores. A premissa
em (1) requer um piso comum nas duas paridades **no espaço completo**.

## 1. Semigrupo para a energia de saltos

Escreva $J$ para a extensão por zero de $[0,L]$ à reta. Na reta a forma
fechada não negativa da energia de saltos é

$$
 \mathcal E[f]=\int_0^\infty G(u)\|f(\cdot+u)-f\|_2^2\,du
 =\int_{\mathbb R}m(\xi)|F_f(\xi)|^2\frac{d\xi}{2\pi},
 \qquad
 m(\xi)=\alpha(\xi)-\alpha_0\ge \max(0,\log(2|\xi|)).
$$

Aqui $G(u)=e^{-u/2}/(1-e^{-2u})$, $F_f(\xi)=\int f(x)e^{i\xi x}dx$ e
$\alpha(\xi)=\Re\psi(1/4+i\xi/2)-\log\pi$, com $\alpha_0=\alpha(0)$.
A cota do multiplicador é a da seção 1 de SYMBOL. Denote por $E$ o
operador dessa forma na reta e por $E_L$ o da forma
$f\mapsto\mathcal E[Jf]$ no intervalo. Esta última é fechada por
restrição ao subespaço de suporte em $[0,L]$ e tem domínio denso
pois contém as funções suaves de suporte interior.

Para $T(t)=e^{-tE}$ e $T_L(t)=e^{-tE_L}$ vale, quase em toda parte,

$$
 |J T_L(t)f|\le T(t)J|f|,\qquad t\ge0. \tag{2}
$$

De fato, para $\epsilon>0$ os resolventes de $I+\epsilon E$ e
$I+\epsilon E_L$ preservam a ordem. Para dado real não negativo $g$,
o minimizador único de $\|z-g\|_2^2+\epsilon\mathcal E[z]$ é não negativo
porque tomar módulo não aumenta nenhuma parcela. O mesmo vale na
restrição. A linearidade dá a preservação da ordem.

Tome agora $g\ge0$ no intervalo, $u=J(I+\epsilon E_L)^{-1}g$ e
$v=(I+\epsilon E)^{-1}Jg$. O vetor $w=(u-v)_+$ é nulo fora do
intervalo e pertence ao domínio de energia pela contração Lipschitz
que fixa zero. Subtraindo as equações fracas testadas com $w$ obtemos

$$
 0=\langle u-v,w\rangle+\epsilon\mathcal E(u-v,w)
 \ \ge\ \|w\|_2^2+\epsilon\mathcal E[w].
$$

A desigualdade nos saltos usa
$(r-s)(r_+-s_+)\ge(r_+-s_+)^2$. Portanto $u\le v$.
Iterando a comparação com $\epsilon=t/n$ e tomando o limite forte
das potências pelo teorema espectral, obtemos (2) para $f\ge0$,
com ambos os semigrupos positivos. O cone positivo é fechado em
$L^2$. Para uma entrada complexa, aplique a ordem às partes reais de
$e^{i\theta}f$ e tome o supremo sobre um conjunto denso enumerável
de fases. Isso prova (2) no caso geral.

## 2. Dominação da perturbação e projeção espectral

Escreva $A_L=E_L+\alpha_0 I+B$, onde $B$ é a soma limitada das
translações e do polo. Para $q=p^j$, $p$ primo e $j\ge1$, ponha
$d_q=\log q$ e $\kappa_q=\log p/\sqrt q$. A convolução $K$ na reta
com a medida positiva

$$
 \mu=\sum_{d_q<L}\kappa_q(\delta_{d_q}+\delta_{-d_q})
     +\mathbf1_{[-L,L]}(s)\,2\cosh(s/2)\,ds
$$

satisfaz $|JBf|\le KJ|f|$. A massa é
$2\sum_{d_q<L}\kappa_q+8\sinh(L/2)$. Temos $L+h<3{,}31$ e
$27<e^{3{,}31}<28$. Há no máximo 15 potências primas, cada peso é
limitado por $\max_{x\ge1}\log(x)/\sqrt x=2/e<3/4$, e
$4\sinh(3{,}31/2)<11$. Logo $\mu(\mathbb R)<45$. Estes números são
majorantes de operadores em módulo mesmo nos cruzamentos de potências
primas. O operador físico mantém os pesos e os sinais exatos.

Se $U(t)=e^{-t(E_L+B)}$, então

$$
 |JU(t)f|\le e^{tK}T(t)J|f| . \tag{3}
$$

Para justificar (3), use a equação de Duhamel

$$
 U(t)f=T_L(t)f-\int_0^t T_L(t-s)B U(s)f\,ds.
$$

Ela segue derivando $T_L(t-s)U(s)f$ para $f$ no domínio de $E_L$,
que é também o domínio de $E_L+B$ pois $B$ é limitado. A identidade
se estende por densidade. Ao iterar, o termo de ordem $k$ tem norma
de operador no máximo $(t\|B\|)^k/k!$ e o resto após $k-1$ termos
tem a mesma cota multiplicada por $e^{t\|B\|}$. Pela dominação (2)
e pela medida positiva, o módulo do termo de ordem $k$, estendido
por zero, é limitado por

$$
 \frac{t^k}{k!} K^k T(t)J|f|.
$$

De fato $K$ e $T(s)$ comutam na reta por serem multiplicadores de
Fourier. O produto dos semigrupos tem tempo total $t$ e o simplex dos
tempos tem volume $t^k/k!$. A convergência em $L^2$ preserva a
desigualdade de módulos e prova (3).

Para $t>1/2$, a inversão de Fourier e Cauchy–Schwarz dão

$$
 \|T(t)\|_{2\to\infty}^2
 \le\frac{1}{2\pi}\int_{\mathbb R}
      \min(1,(2|\xi|)^{-2t})\,d\xi
 =\frac{1+(2t-1)^{-1}}{2\pi}.
$$

Além disso $\|e^{tK}\|_{\infty\to\infty}\le e^{45t}$ pela série de
potências. Seja $P=\mathbf1_{(0,1)}(A_L)$. Para $u\in\operatorname{ran}P$,
o vetor $f=e^{t(A_L-\alpha_0 I)}u$ está bem definido pela restrição
espectral, com $\|f\|_2\le e^{t(1-\alpha_0)}\|u\|_2$ e $U(t)f=u$.
Escolhendo $t=9/16$ e usando $-6<\alpha_0<0$, concluímos

$$
 \|u\|_\infty^2
 \le e^{2t(1+6+45)}\,\frac9{2\pi}\,\|u\|_2^2
 < 2^{86}\|u\|_2^2\qquad (u\ne0). \tag{4}
$$

## 3. Faixa nova e custo do cruzado

Seja $C$ o cruzado que leva a faixa $[L,L+h]$ para a janela antiga,
na convenção de SYMBOL, seção 2. A saída de $C^*$ tem coordenada
$v\in(0,h)$. Para o polo, a integral em $0<r<L$ de
$2\cosh((r+v)/2)$ vale no máximo $4\sinh((L+h)/2)$. A parte
arquimediana usa $G(r+v)\le1+1/(2(r+v))$. Assim

$$
 \begin{aligned}
 |C^*u(v)|
 &\le \left(L+4\sinh((L+h)/2)+\sum_{d_q<L+h}\kappa_q
                 +\tfrac12\log((L+v)/v)\right)\|u\|_\infty\\
 &\le \left(27+\tfrac12\log(1/v)\right)\|u\|_\infty.
 \end{aligned}
$$

Ponha $x=27+\tfrac12\log(1/h)$. A integral do quadrado do último
fator escalar em $(0,h)$ é $h(x^2+x+1/2)\le h(x+1)^2$, por
$v=he^{-s}$. Aplicando (4) a $u=A_L^{-1/2}Pz$, com
$\|u\|_2^2\le2^S\|z\|_2^2$ pela premissa de (1), segue

$$
 b_{\rm low}=\|P A_L^{-1/2}C\|^2
 \le 2^{S+86}h(28+\tfrac12\log(1/h))^2
 =2^{-16}(28+\tfrac12(S+102)\log 2)^2<1. \tag{5}
$$

Para o restante do espectro, o inverso de $A_L$ tem norma no máximo
um. Se $q<q'\le27$ então $d_{q'}-d_q\ge 1/q'\ge 1/27>h$. As saídas
das reflexões parciais de $C$ estão em intervalos disjuntos, logo
a cota de Carleman da seção 2 de SYMBOL fornece

$$
 \|C\|\le
 \pi/2+\sqrt{Lh}\big(1+2\cosh((L+h)/2)\big)
 +\sqrt{15}\,(3/4)<5 .
$$

Por ortogonalidade dos dois blocos espectrais,
$\|A_L^{-1/2}C\|^2\le b_{\rm low}+\|C\|^2<26$. Como $h<\log 2$, a
faixa isolada admite o piso

$$
 d(h)=\alpha_0+2\operatorname{atanh}(e^{-h/2})+
 2\arctan(e^{-h/2})+h-2\sinh(h/2)
 \ge \log(1/h)-7>350.
$$

No complemento de Schur $A_h-C^*A_L^{-1}C$ o custo é inferior a 26.
Para obter um piso no espaço todo, usamos diretamente Young com
$A_L^{1/2}f$ e $A_L^{-1/2}Cg$, reservando metade de $A_L[f]$. Isso dá

$$
 A_{L+h}[f\oplus g]\ge
 2^{-S-1}\|f\|_2^2+\big(d(h)-2(1+5^2)\big)\|g\|_2^2 .
$$

O coeficiente de $\|g\|_2^2$ é maior que 298. Esta é a única absorção
na passagem entre janelas e prova (1).

## 4. Semilarguras e reprodução

A extensão foi unilateral em $[0,L]$. A invariância por translação
da forma física permite recentrar $[0,L+h]$ e restringir o piso
comum a cada uma das paridades do novo centro. Assim o ganho na
**semilargura** é $h/2=2^{-S-103}$. A paridade de um vetor da janela
menor pode mudar após o deslocamento do centro. Por isso o piso
antigo nas duas paridades é indispensável para esta dedução.

| Premissa | Semilargura após um passo | Piso comum após o passo |
|---|---|---|
| M193 em $1{,}61$, $S=432$ | $1{,}61+2^{-535}$ | $2^{-433}$ |
| M194 em $1{,}62$, $S=448$ | $1{,}62+2^{-551}$ | $2^{-449}$ |
| M194 em $1{,}65$, $S=484$ | $1{,}65+2^{-587}$ | $2^{-485}$ |

A premissa da última linha é certificada em [wide-0](wide-0.json)
e [wide-1](wide-1.json) na janela toda, conforme a [prova](PROOF.md).
Os ensaios com restrição de índices, isoladamente, seriam insuficientes.
A partir de $1{,}62$ podemos também aplicar (1) sucessivamente para
$S=448,\ldots,484$. As larguras de entrada continuam abaixo de
$3{,}30$, e a soma geométrica dos 37 incrementos dá o piso $2^{-485}$
em semilargura

$$
 1{,}62 + 2^{-550}(1-2^{-37}).
$$

O alcance desses passos é finito. A estimativa uniforme da seção 6
de SYMBOL continua aberta.

O comando seguinte usa Python 3.12 e python-flint 0.9.0 no diretório M194.

```sh
python -O semigroup194.py
```

A função `check()` em [semigroup194.py](semigroup194.py) verifica as
constantes em Arb com 896 bits para os 53 expoentes de entrada. Essa
precisão resolve diretamente o argumento de atanh próximo de um,
mesmo para $h=2^{-586}$. Os campos com sufixos `_upper` e `_lower`
usam extremos dirigidos de 96 bits no formato
`[mantissa, expoente]` diádico. Para $b_{\rm low}$ registramos o
maior majorante e para o coeficiente da faixa após Young o menor piso.
O programa verifica as implicações sem consultar os registros das
matrizes. A premissa para cada aplicação numérica depende dos
certificados de paridade correspondentes.
