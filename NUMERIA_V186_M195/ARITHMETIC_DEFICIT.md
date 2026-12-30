# M195 · Auditoria do déficit aritmético

A identidade de [M194, §4](../NUMERIA_V186_M194/EXTENSION.md) é válida.
Damos outra prova por transformada de Laplace da soma aritmética, que
dispensa o uso do espectro do operador físico. O comprimento fixo dos
retângulos será $\ell=161/100$. Esta letra não designa a largura total
variável da extensão por faixas.

| Alcance | Resultado |
|---|---|
| Incondicional | A taxa exponencial de $A(T)$ é $\Delta=\sup_\rho|\Re\rho-1/2|$. A mesma taxa pode ser lida nos desvios de **um só sinal em centros primos**, sem somar as potências superiores, pela fórmula (9). |
| Incondicional | $A(T)\ll_\ell\exp(T/2-cT^{3/5}(\log T)^{-1/5})$ para algum $c>0$ e $T$ suficientemente grande. O expoente ainda é linear na escala principal. |
| Incondicional | O erro do trapézio converge a uma constante, com resto $O_\ell(e^{-9T/20})$, quando a integral termina no ponto médio da última célula. |
| Sob RH | $A(T)/T$ converge para um número estritamente positivo e finito. Existe $R_0$, sem valor explícito, tal que a margem apenas com primos excede $0{,}721$ para todo $R\ge R_0$. |
| Equivalente a RH, em aberto | $A(T)=O_{\epsilon,\ell}(e^{\epsilon T})$ para todo $\epsilon>0$, ou a não negatividade eventual da margem apenas nos centros primos. |
| Cálculo finito | Varredura de $A(T)$ até 13, comparação de nove valores da M194, integração dirigida e controle da margem de primos no intervalo $[\ell,13]$. |

## 1. Definições, normalização e potências

Use $q=p^m$ com $p$ primo e $m\ge1$, $u_q=\log q$,
$c_q=\log p/\sqrt q$, e defina

$$
\begin{aligned}
w(v)&=(1-|v|/\ell)_+,\\
K(s)&=\int_{-\ell}^{\ell} w(v)e^{-sv}\,dv
  =\frac{4\sinh^2(\ell s/2)}{\ell s^2},\qquad K(0)=\ell,\\
H_0&=K(1/2)=16\sinh^2(\ell/4)/\ell,\\
P(R)&=\sum_q c_q w(R-u_q),\qquad B_0(R)=H_0 e^{R/2}-P(R).
\end{aligned}
$$

O fator $K(s)$ é a transformada da autocorrelação do retângulo de norma
um. Na notação da M194, $H(z)=K(iz)$ e $H_0=H(i/2)$. A soma é localmente
finita. Para $R\ge\ell$, o deslocamento no outro sentido não contribui
na integral de autocorrelação cruzada sobre $u>0$. O fator dois da
forma aritmética cancela o $1/2$ do cruzado. Cada $c_q$ ocorre uma vez.

Ordene, sem repetição, todos os $u_q\pm\ell>\ell$ em $r_1<r_2<\cdots$
e ponha $r_0=\ell$, $h_j=r_{j+1}-r_j$, $f=(B_0)_+$. A soma em questão é

$$
 A(T)=\sum_{j\ge1,\ r_j\le T}\frac{h_{j-1}+h_j}{2}f(r_j).
 \tag{1}
$$

O primeiro extremo não é somando. O último nó incluído usa seu sucessor
mesmo quando maior que $T$. As potências de 2 asseguram vãos limitados.

## 2. Transformada e polos complexos sem hipótese espectral

Escreva $\rho$ para os zeros não triviais de $\zeta$, com multiplicidade.
Para $\Re s>1/2$ a soma ponderada
$\sum_q c_q e^{-s u_q}=-\zeta'(s+1/2)/\zeta(s+1/2)$ converge absolutamente.
Integração termo a termo na reta e subtração do trecho até $\ell$ dão

$$
\begin{aligned}
 M(s)&=\int_\ell^\infty B_0(R)e^{-sR}\,dR\\
 &=\frac{H_0e^{-(s-1/2)\ell}}{s-1/2}
   +K(s)\frac{\zeta'}{\zeta}(s+1/2)
   +\int_{-\infty}^{\ell}P(R)e^{-sR}\,dR.
 \tag{2}
\end{aligned}
$$

A última integral é inteira, pois $P=0$ à esquerda de $\log2-\ell$.
O resíduo $H_0$ no primeiro termo é cancelado por $-K(1/2)$ no
segundo. No eixo real $s>0$ não há outros polos. Para $0<u<1$ a
identidade $(1-2^{1-u})\zeta(u)=\sum_{n\ge1}(-1)^{n-1}n^{-u}>0$
exclui um zero real, e para $u>1$ vale o produto de Euler.
Cada $\rho$ com $\Re\rho>1/2$ dá um polo em $\rho-1/2$ de resíduo
$m_\rho K(\rho-1/2)\ne0$, pois os zeros de $K$ são imaginários
puros. Aqui $m_\rho$ é a multiplicidade do ponto distinto. Não há
hipótese de simplicidade, espaçamento ou alinhamento.

Defina $I_\pm^0(T)=\int_\ell^T(\pm B_0(R))_+\,dR$. Cada uma das taxas
$\limsup T^{-1}\log(1+I_\pm^0(T))$ é pelo menos $\Delta$.
Para $\Delta=0$ isso segue da não negatividade do logaritmo. Se alguma taxa fosse menor que $\Delta$, escolha $\eta$ estritamente entre essa
taxa e $\Delta$. A transformada da parte de sinal correspondente é
holomorfa em $\Re s>\eta$, por soma sobre intervalos unitários e
convergência local uniforme. Pela diferença em (2) a outra transformada
admite continuação holomorfa ao longo do eixo real $s>\eta$.

Para justificar a última passagem ao semiplano, se uma função $b\ge0$
tivesse abscissa real de convergência $\sigma>\eta$, a continuação a
um disco de raio $r$ em torno de $\sigma$ daria uma série de Taylor
em $s_0=\sigma+r/4$ convergente em $s_0-r/2$. Seus termos nesse ponto
são as integrais de $e^{-s_0R}b(R)(rR/2)^k/k!$, todos não negativos.
Por convergência monótona a transformada convergiria à esquerda de
$\sigma$, absurdo. É o argumento de Landau para transformadas positivas.
Logo ambas as partes são holomorfas no semiplano $\Re s>\eta$. Por
unicidade de continuação sua diferença não pode coincidir com (2),
que tem um polo lá por simetria funcional e pela definição de supremo.

### Majorante independente por inversão

Se $\Delta<1/2$, tome $\Delta<\sigma<1/2$. Pela inversão de Fourier
da função contínua integrável $e^{-R}P(R)$,

$$
 P(R)=\frac{1}{2\pi i}\int_{\Re s=1}
       e^{sR}K(s)\left(-\frac{\zeta'}{\zeta}(s+1/2)\right) ds.
$$

Na faixa $\sigma\le\Re s\le1$ temos $K(s)\ll_\ell(1+|\Im s|)^{-2}$.
Para $|t|\ge 3$, vale
$\zeta'/\zeta(s+1/2)=O_\sigma(\log(2+|t|))$, $t=\Im s$.
De fato, na derivada logarítmica do produto de Hadamard da função
$\xi$, compare os pontos $s+1/2$ e $2+it$. Nos zeros a distância
vertical até 1 cada termo é limitado em função de $\sigma-\Delta$.
Nos restantes a diferença dos recíprocos é
$O((t-\Im\rho)^{-2})$. A contagem de Riemann–von Mangoldt em intervalos
unitários, $O(\log(2+|t|))$, dá a estimativa por soma. Os fatores
elementares e a derivada logarítmica da gama obedecem a essa cota por
Stirling, e a série em $2+it$ é absolutamente limitada. Em particular
a integral inicial converge absolutamente e as integrais horizontais
tendem a zero. Ao mover a reta até $\sigma$ só se cruza o polo em
$1/2$ de resíduo $H_0 e^{R/2}$. Portanto $B_0(R)=O_{\ell,\sigma}(e^{\sigma R})$.
Se $\Delta=1/2$ basta a cota trivial
$|B_0(R)|\ll_\ell (1+R)e^{R/2}$, majorando a soma por todos os inteiros
no suporte. Assim as duas taxas integrais de sinal são exatamente $\Delta$.

Em cada intervalo entre nós sucessivos as únicas quebras internas
são centros de triângulos, onde a inclinação de $P$ cai. Portanto
$B_0$ e $f$ são convexas ali. A integral da corda dá
$I_+^0(T)\le O_\ell(1)+A(T+C)$ para uma cota $C$ dos vãos.
Reciprocamente a soma dos pesos de (1) é $O_\ell(1+T)$ e aplicam-se os
majorantes de $B_0$ demonstrados acima. Concluímos sem usar RH

$$
 \boxed{\displaystyle\limsup_{T\to\infty}\frac{\log(1+A(T))}{T}=\Delta.}
 \tag{3}
$$

## 3. Comparação com a fórmula explícita da M194

Com $s_j=2j+1/2$, a contribuição de índice zero da série de $J$
em [M194, fórmula (3)](../NUMERIA_V186_M194/EXTENSION.md) é
**exatamente** $H_0 e^{-R/2}$. Segue a identidade com sinal definido
$$
 B_0(R)=D(R)+J_*(R),\quad
 J_*(R)=\frac1\ell\sum_{j\ge1}e^{-s_j(R-\ell)}
          \frac{(1-e^{-s_j\ell})^2}{s_j^2}
 =O_\ell(e^{-5R/2})\ge0,\qquad R\ge\ell. \tag{4}
$$

A igualdade decorre de integrar o núcleo da digama contra o triângulo
e somar os polos $H_0(e^{R/2}+e^{-R/2})$ com o custo $-P$.
A integral é finita mesmo no contato $R=\ell$ pelo zero linear de
$w$ na ponta. Por (4) e pela contração da parte positiva, as integrais
unilaterais da M194 diferem de $I_\pm^0$ por quantidades limitadas.

Na outra representação, $D(R)=\sum_\rho K(\rho-1/2)e^{(\rho-1/2)R}$.
Os coeficientes são $O_\ell((1+|\Im\rho|)^{-2})$ e absolutamente
somáveis por contagem em intervalos unitários. A passagem da fórmula
explícita suave aos dois retângulos por molificação na M194 é legítima.
Para $R$ fixo o suporte ampliado é limitado, o produto das transformadas
decai quadraticamente em toda a faixa $|\Im z|\le1/2$ e os fatores
do molificador são uniformemente limitados nela. Na reta o peso
logarítmico mantém a integrabilidade. A simetria funcional troca o
cosseno pela exponencial sob soma absolutamente convergente. Essas
propriedades confirmam o uso da fórmula independentemente do sinal da
forma física e dão ainda $|B_0(R)|\ll_\ell e^{\Delta R}$.

## 4. Ganho incondicional sobre o descarte da soma de primos

Usamos o teorema clássico da região livre de zeros de Vinogradov–Korobov
na seguinte forma, sem precisar de um valor numérico de $c_0>0$.
Para $Y$ suficientemente grande e $|\Im\rho|\le Y$,

$$
 1-\Re\rho\ \ge\
 \frac{c_0}{(\log Y)^{2/3}(\log\log Y)^{1/3}} .
$$

Isto usa também a ausência de zeros em $\Re s=1$ e a finitude dos
zeros em alturas limitadas. Uma referência para a região é K. Ford,
*Zero-free regions for the Riemann zeta function*, em *Number Theory
for the Millennium, II* (2002). A contagem de zeros e o produto de
Hadamard usados acima são os resultados clássicos expostos em
E. C. Titchmarsh, *The Theory of the Riemann Zeta-Function*, 2ª edição
revista por D. R. Heath-Brown (1986).

Ponha $\Phi(R)=R^{3/5}(\log R)^{-1/5}$ para $R$ grande e escolha
$Y=e^{\Phi(R)}$. Nos zeros até $Y$, a soma dos valores absolutos
das contribuições a $D$ é
$$
 \ll_\ell e^{R/2}
 \exp\left(-\frac{c_0R}{(\log Y)^{2/3}(\log\log Y)^{1/3}}\right).
$$
A fração no expoente é $\gg\Phi(R)$. Acima de $Y$, a soma dos módulos
dos coeficientes é $O_\ell(\log Y/Y)$, de novo por contagem de zeros.
Assim, por (4), $|B_0(R)|\ll_\ell\exp(R/2-c_1\Phi(R))$.
A função majorante cresce para $R$ grande. Somando os pesos de (1)
e absorvendo o fator linear mediante redução de $c_1$ obtemos
$$
 A(T)\ll_\ell\exp(T/2-c\Phi(T)),\qquad c>0 . \tag{5}
$$

Em particular $\int_\ell^\infty (1+T)^k e^{-T/2} A(T)\,dT$ converge
para cada $k\ge0$. O ganho sobre $e^{T/2}$ supera toda potência
inversa de $T$, mas o expoente de crescimento permitido continua sendo
$1/2$. Uma cota de taxa zero resolveria RH por (3). A região clássica
não fornece tal cota.

## 5. Erro absoluto no fim da célula

Há uma melhora quantitativa sobre a comparação de taxas. Seja $N=N(T)$
o último índice com $r_N\le T$ e
$m(T)=(r_N+r_{N+1})/2$. Para alguma constante real $C_\ell$,
$$
 A(T)=\int_\ell^{m(T)} f(R)\,dR + C_\ell+O_\ell(e^{-9T/20}). \tag{6}
$$
O uso de $m(T)$ é importante. A troca direta por $T$ poderia custar o
produto do vão pela altura de $f$, que as estimativas acima não fazem
tender a zero incondicionalmente.

**Demonstração.** Usamos o resultado incondicional de R. C. Baker,
G. Harman e J. Pintz, *The difference between consecutive primes, II*,
Proc. London Math. Soc. (3) 83 (2001), 532–562. Para primos consecutivos
$p<p'$ vale $p'-p\ll p^{21/40}$. Logo
$\log p'-\log p\ll p^{-19/40}$. Só os nós $\log p-\ell$ já asseguram
$h_j\ll_\ell e^{-19r_j/40}$ para $r_j$ grande.

No intervalo $[r_j,r_{j+1}]$, a convexidade de $f$ dá erro não negativo
$E_j$ do trapézio sobre a integral. A segunda derivada no interior é uma
medida positiva. Integrando por partes com o núcleo
$(x-r_j)(r_{j+1}-x)/2$ temos
$$
 0\le E_j\le \frac{h_j^2}{8}
   \big(f'_-(r_{j+1})-f'_+(r_j)\big).
$$
As derivadas unilaterais são limitadas em módulo por $O_\ell(e^{n/2})$
para $n\le R\le n+2$. De fato, a estimativa de Chebyshev
$\sum_{q\le x}\log p=O(x)$ sobre potências primas dá
$\sum_{|u_q-R|\le\ell}c_q\ll_\ell e^{n/2}$.
Ao telescopar as diferenças para $n\le r_j<n+1$, somam-se ainda os
saltos **descendentes** das derivadas nos nós internos. Se $B_0(r_j)>0$
cada queda é limitada pela soma dos $c_q/\ell$ correspondentes às
pontas que ali chegam. Se $B_0(r_j)<0$ as derivadas de $f$ são nulas,
e se $B_0(r_j)=0$ há um mínimo de $f$ sem queda de derivada. Assim a
soma das diferenças é $O_\ell(e^{n/2})$. Cada potência contribui por
no máximo duas pontas. Segue
$$
 \sum_{n\le r_j<n+1} E_j
   \ll_\ell e^{-38n/40}e^{n/2}=e^{-9n/20}\,O_\ell(1).
$$

Na meia célula final, aproximar $f$ por $f(r_N)$ custa
$O_\ell(h_N^2 e^{r_N/2})$ pela cota de derivada. Somando tudo obtemos
(6) com $C_\ell=\sum_{j\ge0}E_j-h_0 f(\ell)/2$. Por (4) vale também
(6) com $D_+$ substituindo $f$ e a constante acrescida de
$\int_\ell^\infty(f-D_+)\,dR$. Nenhuma das duas constantes é substituída
por uma estimativa finita nos argumentos sobre os zeros.

### Consequência sob RH

Se RH vale, a série de $D$ é trigonométrica absolutamente convergente,
com média zero, pois $\zeta(1/2)\ne0$. A média $\mu$ de $D_+$ existe.
Com efeito, truncar a série em pares e aproximar a parte positiva
uniformemente por polinômios no intervalo dos valores dá aproximações
uniformes por polinômios trigonométricos, cada qual com média. A média
de $|D|$ é $2\mu$. Ela é estritamente positiva, pois se fosse nula
cada média de $D(R)e^{-i\gamma R}$ seria zero, enquanto algum
coeficiente é positivo. Para ver a última afirmação, sob RH
$K(i\gamma)=4\sin^2(\ell\gamma/2)/(\ell\gamma^2)\ge0$ e sua soma
com multiplicidades é $S=D(0)>0$ pela fórmula explícita na diagonal.
O cálculo independente de $S$ está no §7. De (4), (6) e $m(T)/T\to1$
segue $A(T)/T\to\mu>0$. Se RH falha, (3) implica que o limite superior
dessa razão é infinito.

## 6. Um critério que usa apenas primos

Considere a margem
$$
 B_{\rm pr}(R)=H_0e^{R/2}
   -\sum_{p\ {\rm primo}}\frac{\log p}{\sqrt p}w(R-\log p).
$$
A remoção das potências com expoente maior que um dá uma correção
com limite explícito,
$$
 B_{\rm pr}(R)=B_0(R)+\ell/2+o(1). \tag{7}
$$
De fato, a soma dos quadrados é
$\int w(R-2\log x)\,d\vartheta(x)/x$,
com $\vartheta(x)=\sum_{p\le x}\log p=x+o(x)$ pelo teorema dos
números primos. No suporte
$[e^{(R-\ell)/2},e^{(R+\ell)/2}]$, a função $w(R-2\log x)/x$
se anula nas pontas, é absolutamente contínua e sua derivada é
$O_\ell(x^{-2})$ quase em toda parte. Integrando por partes, o custo de
substituir $\vartheta(x)$ por $x$ é $o(1)$. O termo principal é a área
do triângulo dividida por dois. Para $m\ge3$ há $O_\ell(R)$ expoentes
e $O_\ell(e^{R/3})$ bases candidatas por expoente, cada parcela
$O_\ell(R e^{-R/2})$. A soma é $O_\ell(R^2 e^{-R/6})$.

Entre **centros** primos consecutivos $a=\log p<b=\log p'$,
a soma dos triângulos de primos é convexa. As únicas mudanças de
inclinação no interior são nas pontas, para cima. A exponencial
$H_0e^{R/2}$ fica abaixo de sua corda por no máximo
$H_0 e^{b/2}(b-a)^2/32$, pela cota da segunda derivada. Assim
$$
 B_{\rm pr}(R)\ge
 \min\{B_{\rm pr}(a), B_{\rm pr}(b)\}
       -H_0 e^{b/2}(b-a)^2/32,\qquad a\le R\le b . \tag{8}
$$
A mesma desigualdade vale num subintervalo sem centro primo interior.
Usando o resultado de lacunas citado no §5, a última perda entre
centros é $O_\ell(e^{-9R/20})$.

**Taxa discreta.** Mesmo sem as pontas $\log q\pm\ell$ de (1), temos
$$
 \boxed{\displaystyle
 \limsup_{\substack{p\to\infty\\ p\ {\rm primo}}}
 \frac{\log(1+(-B_{\rm pr}(\log p))_+)}{\log p}=\Delta .} \tag{9}
$$
O sinal aqui é o de **excesso** da soma de primos sobre o termo
principal. A cota superior decorre de (7) e do majorante de $|B_0|$.
Se a taxa fosse menor que $\Delta$, escolha $\eta>0$ estritamente
intermediário. Nos centros o excesso seria $O_\ell(p^\eta)$.
Como $b-a=o(1)$, (8) implica $(-B_{\rm pr}(R))_+\ll_{\ell,\eta}e^{\eta R}$
para todo $R$ grande. Por (7) o mesmo valeria para $(-B_0(R))_+$.
Isto contradiz a taxa de $I_-^0$ provada no §2.

**Critério de sinal.** Para este $\ell$, RH equivale à existência
de um $p_0$ tal que para todo primo $p\ge p_0$,
$$
 \sum_{r\ {\rm primo}}\frac{\log r}{\sqrt r}
 \left(1-\frac{|\log(p/r)|}{\ell}\right)_+
 \le H_0\sqrt p . \tag{10}
$$
A condição implica RH por (9). Para a recíproca, **supondo RH**
todos os coeficientes da série de $D$ são não negativos e
$|D(R)|\le S$. Por (4), (7) e $S<0{,}084$,
$$
 B_{\rm pr}(R)\ge \ell/2-S+o(1)>0{,}721
$$
para todo $R$ suficientemente grande. Isto dá (10) nos centros.
Um resultado eventual com margem positiva tem, portanto, força
suficiente para resolver o problema global. Não temos tal prova
incondicional. Em particular (10) não pode ser adotada como premissa
na certificação de janelas.

## 7. Cálculo intervalar independente

O programa [arithmetic195.py](arithmetic195.py) usa Arb com 384 bits.
Ele não lê tabelas de zeros, matrizes nem resultados anteriores.

**Diagonal.** Pela expressão de energia em termos dos saltos da digama
e a autocorrelação $w$ do retângulo,
$$
 S=\psi(1/4)-\log\pi+2H_0-2\sum_{q<e^\ell} c_q w(u_q)
    +\frac{2}{\ell}\sum_{j\ge0}\frac{1-e^{-s_j\ell}}{s_j^2}.
$$
Os índices ativos são $2,3,4,5$. Depois de 2048 termos a soma restante,
antes do fator $2/\ell$, está entre zero e $s_{2048}^{-2}+1/(2s_{2048})$
pela integral decrescente. Isso dá $0{,}08300386<S<0{,}08315556$,
em concordância com a avaliação por zeta de Hurwitz na M194.

**Soma e ordenação.** O crivo determina a base única de cada potência
até 2300000. A cobertura é verificada até depois do sucessor necessário
para $T=13$. Em vez das somas prefixas da M194, o algoritmo combina
três sequências ordenadas e propaga o valor corrente por integração da
inclinação. As variações em $u_q-\ell,u_q,u_q+\ell$ são respectivamente
$c_q/\ell,-2c_q/\ell,c_q/\ell$. Começamos com valor e inclinação
nulos antes do primeiro contato. A ordenação pelos pontos médios
é conferida por separação estrita em Arb. Para cada $T$ inteiro,
o predecessor e o sucessor são também identificados no crivo a partir
dos pisos de $e^{T\pm\ell}$. Seus pontos médios entram como marcadores.
Calcula-se (1) por trapézios, retirando a contribuição inicial e
acrescentando a meia célula final por seu valor à esquerda.

**Integral.** Em cada trecho afim de $P$, $B_0$ é convexa. Quando ambos
os valores extremos são negativos a integral da parte positiva é zero.
Quando o menor dos dois excede o erro de interpolação exponencial de
(8), integramos a exponencial e a função afim exatamente por primitivas.
No caso restante bissectamos até resolver o sinal ou alcançar largura
menor que $2^{-144}$. Na última alternativa a integral da parte positiva
é limitada pela largura vezes a soma dos módulos dos dois valores de
extremidade, por convexidade. O código exige que cada quantidade tabulada
caiba entre dois diádicos consecutivos de malha $2^{-192}$.

| $T$ | Nós | Positivos | $A(T)$ | $A(T)-\int_\ell^{m(T)}f$ |
|---:|---:|---:|---:|---:|
| 2 | 4 | 4 | 0,029973643 | −0,002823547 |
| 6 | 353 | 183 | 0,077028581 | 0,001091642 |
| 10 | 11201 | 5915 | 0,108430129 | 0,001136624 |
| 11 | 27594 | 14126 | 0,114777611 | 0,001136856 |
| 12 | 68767 | 31984 | 0,123614954 | 0,001136913 |
| 13 | 172567 | 88631 | 0,132410036 | 0,001136929 |

Os nove pares de extremos e as contagens para $2\le T\le10$ coincidem
exatamente com a [M194](../NUMERIA_V186_M194/analysis.json).
Os decimais na tabela foram arredondados e não substituem os diádicos.

**Teste de primos.** A soma apenas em primos é propagada separadamente.
Em $R=\log29$ ambas as somas são confrontadas com uma avaliação
direta dos triângulos. Nos 37125 centros com $\ell<\log p<13$, a
menor margem ocorre em $p=319567$ e excede $0{,}83383147$.
Entre centros, incluindo os trechos até as extremidades $\ell,13$,
(8) dá $B_{\rm pr}(R)>0{,}83383135$. Esta afirmação vale no intervalo
indicado. Não estabelece (10) para os primos maiores, nem positividade
do operador físico até essas larguras.
