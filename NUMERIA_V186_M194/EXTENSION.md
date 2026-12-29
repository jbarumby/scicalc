# Da família de dois intervalos a um critério para todas as janelas

## Resultado e limite da demonstração

Fixamos **um único comprimento** $L=161/100$. Em cada paridade
consideramos a soma ou diferença de dois retângulos de comprimento
$L$ cujos centros distam $R\ge L$. A menor janela centrada que os
contém tem semilargura $a=(R+L)/2$.

* **Resultado finito.** Para $1{,}61\le a\le 6$ o valor da forma física
  nos dois testes de norma um é maior que $1/64$, em todo o intervalo
  de semilarguras. O resultado vale no subespaço de dimensão dois
  gerado pelos retângulos, por ortogonalidade das paridades.
  Não dá o piso do espaço físico inteiro.
* **Resultado analítico.** A seção 4 reduz a positividade em janelas
  arbitrárias a uma estimativa unilateral de crescimento de uma
  soma escalar de déficits aritméticos. Os pontos de avaliação são
  $\log(q)\pm L$, com $q$ potência prima. A taxa exponencial dessa
  soma é exatamente $\sup_\rho|\Re\rho-1/2|$. A redução usa os zeros
  em suas posições complexas, sem hipótese sobre o alinhamento deles.
* **Questão aberta.** Falta provar que essa taxa é zero. A estimativa
  necessária é equivalente a RH. A verificação em um intervalo limitado
  de $R$ não decide a taxa.

O cálculo finito em [strip194.py](strip194.py) é independente das
matrizes de Legendre. Nenhuma de suas parcelas é descontada nos
certificados matriciais.

## 1. Retângulos e sinais na fórmula explícita

Trabalhamos com a [forma física S37](../NUMERIA_V186S37/replay/NUMERIA_V186S37/PROOF.md).
Em qualquer janela limitada usamos a mesma normalização e todas as
potências primas cujo deslocamento é menor que a largura da janela.
Seja $T_b g(x)=g(x-b)$ e defina

$$
g(x)=L^{-1/2}\mathbf 1_{[-L/2,L/2]}(x),\qquad
f_\pm=\frac{T_{-R/2}g\pm T_{R/2}g}{\sqrt 2}.
$$

Para $R=L$ os dois suportes só se encontram num ponto. Nessa igualdade
e para $R>L$ valem $\|f_+\|=\|f_-\|=1$. A soma é par e a diferença
é ímpar. Com $F_f(z)=\int f(x)e^{izx}\,dx$ e
$h_f(z)=F_f(z)\overline{F_f(\bar z)}$, temos

$$
w(u)=\langle g,T_u g\rangle=(1-|u|/L)_+,\qquad
H(z)=h_g(z)=\frac{4\sin^2(Lz/2)}{Lz^2},\quad H(0)=L,\qquad
h_{f_\pm}(z)=H(z)(1\pm\cos(Rz)).
$$

Os retângulos pertencem ao domínio da forma, pois suas transformadas
são $O((1+|t|)^{-1})$ no eixo real. Para ver diretamente a legitimidade
da fórmula explícita, convolva com um mollificador real par, positivo,
de integral um e suporte em $[-\epsilon,\epsilon]$. Tome uma janela
ligeiramente maior, fixa. As transformadas do mollificador convergem
a 1 e são limitadas por $e^{\epsilon/2}$ em $|\Im z|\le1/2$.
Na reta real há convergência na norma com peso $\log(2+|t|)$ por
dominação. Na faixa, o produto das transformadas dos retângulos
é $O_{L,R}((1+|\Re z|)^{-2})$. A estimativa incondicional de
Riemann–von Mangoldt de $O(\log(2+T))$ zeros por intervalo unitário de
altura $T$, com multiplicidades, dá convergência absoluta e passagem
ao limite. A parte aritmética na janela maior tem apenas um número
finito de translações limitadas. No limite o contato exato nos
extremos tem medida nula. Para funções gerais no domínio vale o
[argumento de densidade e valor médio da S32](../NUMERIA_V186S37/replay/NUMERIA_V186S32/PROOF.md),
que só exige suporte limitado e usa todas as potências ativas nesse
suporte.

Para fixar a contagem utilizada aqui e no passo 3, usamos a fórmula
de Riemann–von Mangoldt na forma clássica
$N(T)=\frac{T}{2\pi}\log(T/(2\pi))-\frac{T}{2\pi}+O(\log T)$
para $T\to\infty$, contando com multiplicidade os zeros não triviais
com $0<\Im\rho\le T$. Veja E. C. Titchmarsh, *The Theory of the
Riemann Zeta-Function*, 2ª edição revista por D. R. Heath-Brown,
Oxford, 1986, capítulo IX. A cota por intervalo unitário segue
por diferença. Não usamos estimativas condicionais de multiplicidade.

**Passagem ao domínio logarítmico.** Incluímos os detalhes porque a
conclusão condicional da seção 4 exige o espaço inteiro. A norma de
Fourier ponderada tem peso $w_0(t)=\sqrt{\log(2+|t|)}$ na função.
Para $\lambda\uparrow1$ em $[1/2,1)$, a dilatação
$f_\lambda(x)=\lambda^{-1/2}f(x/\lambda)$ corresponde a
$\lambda^{1/2}F_f(\lambda t)$. Esses operadores são uniformemente
limitados nessa norma, pois $w_0(t/\lambda)^2\le2w_0(t)^2$.
A continuidade forte segue por densidade das funções contínuas de
suporte compacto **na variável de Fourier**. Molificar depois da
dilatação, com raio menor que a folga até a borda, aproxima $f$ na
mesma norma por funções suaves de suporte interior, preservando
a paridade.

Escreva $z_\rho=(\rho-1/2)/i$ para cada zero não trivial $\rho$.
Para a continuidade da soma use o valor médio sub-harmônico de
$|F_f|^2$ em discos unitários centrados nos $z_\rho$ e
$\bar z_\rho$. Os discos estão em $|\Im z|\le3/2$. Por contagem
a sobreposição é $O(\log(2+|\Re z|))$. Para $|y|\le3/2$, escreva
$F_f(t+iy)$ como a convolução de $F_f$ com a transformada de
$\chi(x)e^{-yx}$ dividida por $2\pi$, onde $\chi$ é suave de suporte
compacto e vale um na janela fixa. Esses núcleos têm decaimento
rápido uniforme em $y$. Como $w_0(t+u)\le w_0(t)+w_0(u)$, a
desigualdade de Young limita $\|w_0 F_f(\cdot+iy)\|_2$ por
$C_a\|w_0 F_f\|_2$. Integrando nos discos obtemos

$$
\sum_\rho \left(|F_f(z_\rho)|^2+|F_f(\bar z_\rho)|^2\right)
\le C'_a \|w_0 F_f\|_2^2 .
$$

Cauchy–Schwarz dá continuidade da forma polarizada no lado dos zeros.
O lado físico é contínuo nessa norma, pois
$\alpha(t)=\log(2+|t|)+O(1)$ pela assíntota da digama, as
translações são finitas em número e os polos são funcionais limitados
em cada suporte. Isto justifica a extensão sem impor restrição aos
valores de contorno de $f$.

Denote por $S=W[g]$ a diagonal e por $D(R)$ a
metade da diferença dos dois valores da forma. A fórmula explícita dá

$$
W[f_+]=S+D(R),\quad W[f_-]=S-D(R),\qquad
D(R)=\sum_\rho H(z_\rho)\,e^{(\rho-1/2)R}.
\tag{1}
$$

A simetria $\rho\leftrightarrow1-\rho$ e a paridade de $H$ permitem
substituir o cosseno pela exponencial na soma absolutamente convergente.
Os pares conjugados tornam $D$ real. A igualdade com o cosseno vale
para qualquer $R$, inclusive para a continuação de $D$ a $0\le R<L$.
Nessa última faixa os $f_\pm$ em geral não têm norma um.

## 2. Cálculo físico independente dos zeros

Seja $c_q=\log p/\sqrt q$ para $q=p^m$, $u_q=\log q$,
$G(u)=e^{-u/2}/(1-e^{-2u})$ para $u>0$ e
$\alpha_0=\psi(1/4)-\log\pi$. A autocorrelação de $f_\pm$ é

$$
w(u)\ \pm\ \frac{w(u-R)+w(u+R)}2.
$$

Para $R\ge L$, o segundo termo deslocado $w(u+R)$ é zero em $u>0$.
A parte arquimediana em autocorrelações $r$ reais pares é
$\alpha_0r(0)+2\int_0^\infty G(u)(r(0)-r(u))\,du$ pela representação
integral da digama. A diferença é $O(u)$ na origem, inclusive em
$R=L$. Essa identidade também decorre de Tonelli aplicado ao
multiplicador $1-\cos(tu)$ de cada forma quadrática. A soma
aritmética é $-2\sum_q c_q r(u_q)$ e os polos dão
$h_f(i/2)+h_f(-i/2)$. Com $B=2H(i/2)=32\sinh^2(L/4)/L$ segue

$$
\begin{aligned}
S&=\alpha_0+2\int_0^\infty G(u)\min(u/L,1)\,du
       -2\sum_q c_q w(u_q)+B,\\
P(R)&=\sum_q c_q w(R-u_q),\qquad
J(R)=\int_{-L}^L G(R+v)w(v)\,dv,\\
D(R)&=B\cosh(R/2)-J(R)-P(R).
\end{aligned}
\tag{2}
$$

Assim a contribuição de 27 ao cruzado é
$-(\log3/\sqrt{27})\,w(R-\log27)$. Ela diminui o teste par e aumenta
o ímpar. A contribuição à diagonal $S$ é nula. O fator dois presente
na diagonal já se cancelou com o $1/2$ do cruzado.

Com $s_j=2j+1/2$, expanda $G(u)=\sum_{j\ge0}e^{-s_j u}$.
Os integrandos são não negativos. Integrando a rampa e o triângulo,

$$
\begin{aligned}
2\int_0^\infty G(u)\min(u/L,1)\,du
 &=\frac2L\sum_{j\ge0}\frac{1-e^{-s_j L}}{s_j^2},\\
J(R)&=\frac1L\sum_{j\ge0}
 e^{-s_j(R-L)}\frac{(1-e^{-s_j L})^2}{s_j^2}.
\end{aligned}
\tag{3}
$$

Usamos $\sum s_j^{-2}=\zeta(2,1/4)/4$ na diagonal e em $J(L)$.
Para $d\ge0$ a soma a partir do primeiro termo omitido $k$ de
$e^{-s_j d}/s_j^2$ é no máximo
$e^{-s_k d}(s_k^{-2}+1/(2s_k))$, pelo primeiro termo e pela integral
decrescente. A mesma cota vale com o fator $(1-e^{-s_j L})^2$.
No programa os restos são incluídos nos raios das bolas. As duas
somas exponenciais em $L$ e $2L$ usam 100 termos. Fora de $R=L$,
as sondas usam 4096 e a varredura usa 5, 16, 48 ou 256 conforme
$R-L$. O limite do resto é aplicado em cada caso.

## 3. Verificação de um contínuo de semilarguras

O programa verifica com Arb em 320 bits que
$\lfloor e^{12}\rfloor=162754$, e enumera pelo crivo de Eratóstenes
as 15040 potências primas até esse inteiro. O termo $P$ é contínuo
e afim entre os pontos consecutivos $u_q-L,u_q,u_q+L$. As mudanças
de inclinação nessa ordem são $(1,-2,1)c_q/L$. Ordenamos pelos
pontos médios e verificamos cada desigualdade estrita **com os
intervalos**. A soma no início é calculada diretamente. O valor
ao final da varredura tem de intersectar a segunda soma direta.

Pela série (3), $J$ decresce e
$F(R)=B\cosh(R/2)-J(R)$ cresce. Portanto, entre dois extremos
$r<t$ do mesmo trecho afim, temos os pisos

$$
\begin{aligned}
W[f_+]&\ge S+F(r)-\max(P(r),P(t)),\\
W[f_-]&\ge S-F(t)+\min(P(r),P(t)).
\end{aligned}
$$

Se necessário dividimos o trecho ao meio e repetimos. Os 19475
pontos de quebra interiores resultaram em 20598 painéis finais,
com profundidade máxima 4. Em $L\le R\le 12-L$ os pisos calculados
são maiores que $0{,}01570$ no par e $0{,}01564$ no ímpar. Em particular
ambos excedem $1/64$. Cada painel inclui os extremos. O resumo
`continuous` contém os pisos diádicos, as contagens e o SHA-256 do
percurso dos eventos e das margens de cada painel. A reprodução
elimina a necessidade de armazenar uma tabela de 20598 linhas.

Há seis sondas separadas. Os números na tabela estão arredondados
para leitura. As cotas dirigidas estão em `samples`, com unidade
$2^{-192}$. A tríade de contato usa $R=\log27-L$ e
$R=\log27-L\pm2^{-40}$, de modo que a variação em $a$ é $2^{-41}$.
No centro usa-se a igualdade algébrica para fixar o comprimento de
contato em zero. No lado direito o valor de $P$ vindo de 27 é
$c_{27}2^{-40}/L$.

| Semilargura | $W[f_+]$ | $W[f_-]$ | Termo de 27 em $P$ |
|---|---:|---:|---:|
| $1{,}61$ | 0,02854777 | 0,13776328 | 0 |
| $1{,}62$ | 0,05215110 | 0,11415994 | 0 |
| $\log(27)/2-2^{-41}$ | 0,08971168 | 0,07659936 | 0 |
| $\log(27)/2$ | 0,08971168 | 0,07659936 | 0 |
| $\log(27)/2+2^{-41}$ | 0,08971168 | 0,07659936 | $1{,}19436\cdot10^{-13}$ |
| $1{,}65$ | 0,09143562 | 0,07487543 | 0,0005467101 |

## 4. Um critério de crescimento para janelas arbitrárias

### Passo 1. A taxa do erro unilateral

Para todo $T\ge L$ defina

$$
\Delta=\sup_\rho|\Re\rho-1/2|,\qquad
I_\pm(T)=\int_L^T(\pm D(R))_+\,dR.
$$

Temos a identidade incondicional

$$
\limsup_{T\to\infty}\frac{\log(1+I_+(T))}{T}
=
\limsup_{T\to\infty}\frac{\log(1+I_-(T))}{T}
=\Delta .
\tag{4}
$$

**Prova.** A convergência de $\sum_\rho |H(z_\rho)|$ em (1) dá
$|D(R)|\le C_L e^{\Delta R}$, provando as cotas superiores.
Para $\Re s>1/2$, por convergência absoluta,

$$
M(s)=\int_0^\infty e^{-sR} D(R)\,dR
=\sum_\rho \frac{H(z_\rho)}{s-(\rho-1/2)} .
\tag{5}
$$

O lado direito é meromorfo no plano por convergência normal em
compactos sem polos, usando o decaimento quadrático de $H$ na
faixa dos $z_\rho$. Em $s=\rho-1/2$ com $\Re s>0$ o resíduo é a
multiplicidade vezes $H(z_\rho)\ne0$, pois os zeros de $H$ são
reais. Distintos zeros de zeta dão polos distintos, sem identificação
de frequências por amostragem. No eixo real positivo não há polos.
Com efeito, para $0<x<1$, a série alternada
$\eta(x)=(1-2^{1-x})\zeta(x)$ é positiva e o fator à direita é negativo.

Se uma das taxas à esquerda de (4) fosse estritamente menor que
$\Delta$, escolha $\eta$ estritamente entre elas. A transformada de
Laplace da parte correspondente de $D$ seria holomorfa em $\Re s>\eta$,
pela soma sobre intervalos unitários e a cota para a integral
acumulada. O trecho $[0,L]$ acrescenta uma função inteira. A
transformada da outra parte, inicialmente definida para $\Re s>1/2$,
admitiria então continuação holomorfa ao longo da reta real $s>\eta$
por (5).

Recordemos o argumento de Landau nesse uso. Se $b(R)\ge0$ tem
abscissa real de convergência $\sigma>\eta$ e a sua transformada se
prolonga a um disco de raio $r>0$ em torno de $\sigma$, tome
$s_0=\sigma+r/4$. A expansão de Taylor em $s_0$ converge em
$s_0-r/2<\sigma$. Seus termos nesse ponto são as integrais de
$e^{-s_0R}b(R)(rR/2)^n/n!$, pois se pode derivar à direita da
abscissa. Por convergência monótona a integral converge à esquerda
de $\sigma$, contradição. Logo a outra parte de $D$ também tem
transformada holomorfa em $\Re s>\eta$. A diferença dessas funções
não pode ter o polo que (5) tem nesse semiplano, pela definição de
$\Delta$ e a simetria funcional. Isto prova (4).

Em particular, basta uma estimativa subexponencial **de um só sinal
em média**. Nenhum limite inferior sobre distâncias entre zeros foi
usado para impedir cancelamentos.

### Passo 2. Uma soma apenas em nós aritméticos

Eliminemos inclusive a integral sobre $R$ da condição suficiente.
Seja $r_1<r_2<\ldots$ a união ordenada, sem repetições, dos pontos
$u_q-L$ e $u_q+L$ maiores que $L$, com $r_0=L$.
Os vãos são limitados, pois $u_{2^m}=m\log2$. Defina

$$
\begin{aligned}
B_0(R)&=H(i/2)e^{R/2}-P(R),\\
A(T)&=\sum_{j\ge1,\ r_j\le T}
\frac{r_{j+1}-r_{j-1}}{2}\,(B_0(r_j))_+ .
\end{aligned}
$$

O erro $B_0-D=J(R)-H(i/2)e^{-R/2}$ é $O_L(e^{-R/2})$ por (3).
Em cada $[r_j,r_{j+1}]$ as únicas quebras interiores de $P$ são
os centros dos triângulos, onde a inclinação diminui. Assim $B_0$
é convexa nesse intervalo, e também sua parte positiva. Integrar a
corda sobre o intervalo fornece o peso trapezoidal acima. Para algum
$C$ que limite os vãos,

$$
I_+(T)\le O_L(1)+A(T+C).
$$

O termo inicial em $r_0$ é uma constante. Reciprocamente,
$B_0(r_j)=O_L(e^{\Delta r_j})$ e a soma dos pesos até $T$ é $O_L(1+T)$
por telescopia. Logo

$$
\boxed{\displaystyle
\limsup_{T\to\infty}\frac{\log(1+A(T))}{T}=\Delta .}
\tag{6}
$$

Esta é uma condição exclusivamente aritmética. Se $x=e^R$, o déficit
é calculado por

$$
B_0(\log x)
=H(i/2)\sqrt{x}
-\sum_{xe^{-L}<q<xe^L}
\frac{\log p}{\sqrt q}
\left(1-\frac{|\log(x/q)|}{L}\right),
\qquad q=p^m.
$$

**Verificação da soma finita.** O programa [deficit194.py](deficit194.py)
calcula $A(T)$ para $T=2,\ldots,10$. Ele mantém as somas prefixas de
$c_q$ e $u_q c_q$. No lado esquerdo do triângulo de centro $r_j$,
cada parcela de $LP(r_j)$ vale $(L-r_j)c_q+u_q c_q$. No direito
ela vale $(L+r_j)c_q-u_q c_q$. Cada extremidade simbólica tem peso
zero. A ordenação e os sinais dos déficits são resolvidos por
intervalos. O peso do último nó incluído conserva o seu sucessor
mesmo que este ultrapasse $T$. Os nós são gerados até $12-L>10$
e o programa verifica que o sucessor necessário está nessa faixa.

| $T$ | Nós | Déficits positivos | $A(T)$ aproximado |
|---:|---:|---:|---:|
| 2 | 4 | 4 | 0,02997364 |
| 4 | 67 | 47 | 0,06176900 |
| 6 | 353 | 183 | 0,07702858 |
| 8 | 1919 | 936 | 0,09190707 |
| 10 | 11201 | 5915 | 0,10843013 |

A condição em aberto é $A(\log X)=O_{\epsilon,L}(X^\epsilon)$
para todo $\epsilon>0$. Uma via suficiente seria um limite para a
medida ponderada dos nós com déficit grande. Em particular, se em
cada bloco $n\le r_j<n+1$ e para $y\ge1$ a soma dos pesos dos nós
com $B_0(r_j)>y$ fosse no máximo
$C_{\epsilon,L}e^{\epsilon n}/y$, bastaria integrar em $y$ até
$H(i/2)e^{(n+1)/2}$. O custo por bloco seria
$O_{\epsilon,L}((1+n)e^{\epsilon n})$. No sentido inverso, Markov e
o limite para $A$ dão esse controle de exceções. O simples descarte
de $P\ge0$ só fornece taxa $1/2$. É preciso demonstrar o cancelamento
do termo principal com a soma sobre potências primas.

### Passo 3. O que o limite conjectural daria

Se a taxa em (6) fosse zero, (4)–(6) forçariam todos os zeros não
triviais sobre a reta crítica. A fórmula explícita em qualquer suporte
limitado seria uma soma de módulos quadrados. Reciprocamente, se a
positividade valesse em todas as janelas, já teríamos
$S-D(R)\ge0$ para todo $R\ge L$ apenas com os testes ímpares acima.
Assim $I_+(T)=O_L(1+T)$, o que por (4) implica a taxa zero. O mesmo
argumento funciona com os testes pares e $I_-$. Se $\Delta>0$, (4)
obriga cada sinal a produzir valores negativos de sua respectiva
forma em janelas arbitrariamente grandes.

A taxa zero também implicaria positividade estrita em cada janela
limitada. Para provar essa implicação, suponha deduzida a taxa zero.
Denote os zeros por
$1/2+i\gamma$ e a multiplicidade por $m(\gamma)$. Para qualquer
comprimento fixo $b>0$, module um retângulo de norma um de comprimento
$b$ por $e^{-i\gamma x}$. A soma de quadrados desse teste contém
$m(\gamma)b$ na frequência $\gamma$. A fórmula no espaço físico dá

$$
m(\gamma)b\le \log(2+|\gamma|)+C_b.
$$

De fato, a decomposição em paridades é ortogonal para a forma e a
soma sobre os pares $\gamma,-\gamma$ anula os cruzados. A parte
arquimediana usa $\alpha(t)\le\log(2+|t|)+O(1)$,
$\log(2+|t|)\le\log(2+|\gamma|)+\log(2+|t-\gamma|)$
e Plancherel aplicado ao retângulo antes da modulação. Com a medida
$dt/(2\pi)$ na reta inteira a densidade
$|F_{g_b}(t-\gamma)|^2$ tem integral um e o termo com
$\log(2+|t-\gamma|)$ tem integral independente de $\gamma$.
As translações e os polos são limitados em função de $b$.
Se $M(T)$ é a maior multiplicidade até $T$, então
$M(T)\le(\log(2+T)+C_b)/b$. Fazendo primeiro $T\to\infty$ e
depois $b\to\infty$ resulta $M(T)=o(\log T)$. Logo, por
Riemann–von Mangoldt,

$$
\frac{N_{\rm distintas}(T)}{T}
\ge\frac{N(T)}{T\,M(T)}\longrightarrow\infty.
$$

Para um $f$ não nulo de suporte em $[-a,a]$,
$|F_f(z)|\le\|f\|_1e^{a|z|}$. Retire eventual zero na origem por
$G_0(z)=F_f(z)/z^k$ com $G_0(0)\ne0$. Pela fórmula de Jensen
para uma função holomorfa num disco, o número de zeros de $G_0$ em
$|z|\le T$ multiplicado por $\log 2$ é no máximo
$\log\max_{|z|=2T}|G_0(z)|-\log|G_0(0)|=O_f(1+T)$.
Assim nenhum vetor não nulo anularia todos os termos da soma de
quadrados.

Além disso, um conjunto limitado na norma de forma mais norma $L^2$
com coeficiente suficientemente grande tem cauda uniforme de energia
$L^2$ de Fourier de ordem $O(1/\log(2+T))$ fora de $[-T,T]$,
pois $\alpha(t)=\log(2+|t|)+O(1)$ e as outras parcelas são limitadas.
A restrição de Fourier da janela para $[-T,T]$ é Hilbert–Schmidt.
Isso dá imersão compacta do domínio de forma no espaço físico. O
operador tem resolvente compacto, e a ausência de vetor nulo junto
com a não negatividade daria um piso positivo para cada janela finita.

**Não há um piso positivo comum a todas as janelas**, mesmo nessa
situação condicional. O retângulo sem modulação, de comprimento $b$,
teria valor no máximo $(4/b)\sum_\gamma\gamma^{-2}$, que tende a zero.
A soma converge pelo mesmo controle de contagem e não há zero em
$1/2$. O limite de largura infinita exige controlar o sinal com
margens que podem decair. Os registros finitos desta etapa preservam
`global_growth_proved=false`.
