# Momentos arquimedianos em janelas de qualquer largura finita

O contorno único de S44 usa $3a/2<\pi$, com $a$ a semilargura.
A divisão em discos locais de [taylor194.py](taylor194.py) elimina
essa restrição para o cálculo dos momentos refletidos. A auditoria
abaixo usa duas fórmulas independentes e a mesma biblioteca Arb.
O resultado trata de uma parte da montagem. A positividade da forma
completa continua a exigir controle dos demais termos e dos cruzados.

## 1. Definição e cobertura

Ponha $L=2a>0$ e, para inteiros $j\ge0$, defina

$$
F(z)=\frac{4ze^{-z/2}}{1-e^{-2z}}=\frac{2ze^{z/2}}{\sinh z},
\qquad F(0)=2,\qquad
M_j(a)=\frac1L\int_0^L F(z)(1-z/L)^j\,dz .
$$

São os momentos de S44 com reflexão. Na expressão da
[auditoria M193](../NUMERIA_V186_M193/AUDIT.md), basta substituir
$z=2as$. A combinação cumulativa dos momentos vem de
$[1-(1-s)^{k+1}]/s=\sum_{j=0}^{k}(1-s)^j$.

A partição começa em $[0,\min(1,L)]$. Se $L>1$ acrescentamos
$[r,\min(2r,L)]$ para $r=1,2,4,\ldots$ enquanto $r<L$.
Os interiores são disjuntos e o número de painéis é
$1+\max(0,\lceil\log_2 L\rceil)$. O código usa extremos racionais
e duplicação exata. Para um painel de centro $c$ e semicomprimento
$h$ usamos o disco $|z-c|\le3h/2$.

No primeiro disco, $|\Im z|\le b=3/4$ e $\Re z\le5/4$.
Para $z=x+iy$, temos
$|\sinh z|^2=\sinh^2 x+\sin^2 y\ge |z|^2(\sin b/b)^2$.
De fato $|\sinh x|\ge|x|$ e $\sin u/u$ decresce em $[0,b]$.
A singularidade na origem é removível. Vale então

$$
|F(z)|\le C_0=2e^{5/8}\frac b{\sin b}.
$$

Nos demais discos, se o extremo direito é $v\le 2r$, temos
$\Re z\ge(5r-v)/4\ge3r/4$ e $|z|\le(5v-r)/4\le9r/4$.
Assim $|1-e^{-2z}|\ge1-e^{-3r/2}$ e

$$
|F(z)|\le C_r=\frac{9r e^{-3r/8}}{1-e^{-3r/2}}.
$$

Cada disco tem vizinhança sem polos. Essas estimativas também
cobrem o último painel quando o seu comprimento é menor que $r$.

## 2. Erro uniforme e integração

Expandindo $F(c+ht)=\sum_{i\ge0}f_i t^i$ e tomando $C$ do painel,
Cauchy fornece $|f_i|\le C(2/3)^i$. O erro ao guardar $i<N$
é no máximo $3C(2/3)^N$ em $|t|\le1$. Como o peso
$(1-z/L)^j$ está em $[0,1]$ no segmento real, qualquer $M_j$
admite a cota comum para o erro de truncamento

$$
E=\sum_{\text{painéis}}\frac{2h}{L}\,3C(2/3)^N .
$$

O comprimento relativo $2h/L$ ocorre uma única vez.
Para uma meta de $B$ bits, escolhemos $N$ em múltiplos de 16
até $3C(2/3)^N<2^{-B}/8$ em cada painel. A soma dos comprimentos
relativos é 1. Conferimos o limite de $E$ pela soma dirigida.

A contribuição polinomial do painel é

$$
\frac hL \sum_{r=0}^{j}
\binom jr(1-c/L)^{j-r}(-h/L)^r
\sum_{\substack{0\le i<N\\ i+r\ \mathrm{par}}}
\frac{2f_i}{i+r+1}.
$$

Essa expressão integra exatamente o polinômio pelos momentos
dos monômios em $[-1,1]$. Os coeficientes e as somas são avaliados
em bolas Arb com $B+128$ bits. O algoritmo soma ao resultado uma
bola de centro zero e raio que majora $E$, uma única vez por momento.
Exige finitude e raio final menor que $2^{-B}$ ou interrompe o cálculo.
A estimativa de Cauchy vale para qualquer $L>0$. A precisão de trabalho
escolhida não é uma garantia prévia de êxito para qualquer grau e largura.

## 3. Comparação por zeta de Hurwitz

Uma via de verificação independente evita os polinômios de Taylor.
Para $z>0$ escreva $b_k=2k+1/2$. A expansão geométrica dá
$F(z)=4z\sum_{k\ge0}e^{-b_kz}$. Todos os termos são positivos,
portanto Tonelli e a integral gama dão

$$
\int_0^\infty z^r F(z)\,dz
=4(r+1)!\sum_{k\ge0}b_k^{-r-2}
=2^{-r}(r+1)!\,\zeta(r+2,1/4).
$$

Para restringir a integral a $[0,L]$, subtraímos a soma dos
seguintes termos, obtidos por integrações por partes,

$$
T_{r,k}
=\frac{4(r+1)!e^{-b_kL}}{b_k^{r+2}}
\sum_{\ell=0}^{r+1}\frac{(b_kL)^\ell}{\ell!}.
$$

Em cada parcela, a potência de $b_k$ após reunir os fatores
é $\ell-r-2\le-1$. Logo $T_{r,k+1}\le e^{-2L}T_{r,k}$.
Após $m$ termos explícitos subtraímos uma única vez o intervalo
$[0,T_{r,m}/(1-e^{-2L})]$ para o restante. Denotando por $J_r$
a integral assim limitada em $[0,L]$, a fórmula binomial dá
$M_j=\sum_{r=0}^{j}(-1)^r\binom jr J_r/L^{r+1}$.
A expansão binomial finita é feita depois do controle das séries
positivas.

## 4. Auditoria reproduzível

A função `audit()` de [taylor194.py](taylor194.py) usa $B=192$,
$m=32$ e os graus de 0 a 8. Ela também verifica a positividade
e o decréscimo estrito dos momentos. Cada comparação exige
interseção comum dos intervalos e raio menor que $2^{-192}$
em cada via. Os extremos diádicos ficam registrados como
`[mantissa, expoente]` em base 2.

| Semilargura | Painéis locais | Confrontos com Hurwitz | Confrontos com S44 |
|---:|---:|---:|---:|
| $81/50$ | 3 | 9 | 9 |
| $33/20$ | 3 | 9 | 9 |
| $3$ | 4 | 9 | Contorno recusado |
| $10$ | 6 | 9 | Contorno recusado |
| $100$ | 9 | 9 | Contorno recusado |

Nas últimas três linhas verificamos também que a rotina S44
interrompe a execução pela condição do contorno antigo.
Os 45 confrontos com Hurwitz e os 18 com S44 dizem respeito
somente aos graus e semilarguras da tabela. O argumento das
seções 1 e 2 permite recalcular os momentos a qualquer semilargura
finita. Nenhum destes testes implica um piso positivo em janelas
arbitrárias.
