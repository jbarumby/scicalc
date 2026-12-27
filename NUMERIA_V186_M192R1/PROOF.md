# M192R1–MANDL · demonstração na janela S37

## Enunciado

Fixe a semilargura racional $a$ do campo `M192R1.head.width` e
$p=0$ ou $1$. A base ortonormal na paridade é
$e_n(x)=\sqrt{(2n+1)/(2a)}P_n(x/a)$, $n=2j+p$, $-a\le x\le a$.
$E_h$ sintetiza os índices $0\le j<h$ e $Q_J$ contém aqueles com $j\ge J$.
Usamos a forma S37, com a mesma normalização e o mesmo domínio de
[M31](../NUMERIA_V186_M31/PROOF.md),

$$
\mathcal W=K^*\big(\Re\psi(1/4+it/2)-\log\pi\big)K-\mathcal A+\mathcal P,
\qquad \int_0^\infty \log(2+t)|Kf(t)|^2\,dt<\infty.
$$

Aqui $K$ é a isometria cosseno ou seno no semieixo, $\mathcal A$ soma as
translações com extensão por zero por $\pm\log q$ de peso
$\log r/\sqrt q$ para as 13 potências $q=r^k\le23$, e
$\mathcal P=2(-1)^p vv^*$ com $v$ a projeção de $e^{x/2}$.
Provamos no domínio de forma em $E_{193}\oplus Q_{193}$ que

$$
\mathcal W[f]\ \ge\ \delta_p\|f\|^2,\qquad
\delta_0=2^{-376},\qquad \delta_1=2^{-364}.
$$

É uma conclusão para esta largura e esta forma. A prova usa os lemas
dos insumos autenticados S37, S41, S43 e S44 e as construções de M31,
M45, M160 e M192. Não usa RH ou uma identificação com S30. O princípio
variacional sob restrições e a identidade de momentos foram indicados
no pedido com referência a F. Mandl. A argumentação abaixo é direta
e independe da paginação do livro.

## 1. Diagnóstico e teste variacional com restrição

Considere cada minorante reduzido $N$ de ordem 600 sem deslocamento.
A construção está nas seções seguintes. Permute o índice 192 para o
fim, mantendo em ordem os demais. Então

$$
N=\begin{pmatrix}A&b\\b^*&c\end{pmatrix},\qquad
\sigma=c-b^*A^{-1}b,\qquad A\succeq\ell I.
$$

A Cholesky dirigida nas 599 coordenadas certifica $\ell=2^{-372}$ no
par e $2^{-360}$ no ímpar, de novo para cada matriz. Fixar a coordenada
192 em 1 e escrever as outras como $-x$ dá a função
$q(x)=c-2\Re(b^*x)+x^*Ax$. O mínimo é $\sigma$, atingido em $A^{-1}b$.
De fato, expandindo $r=b-Ax$, obtemos

$$
b^*A^{-1}b=2\Re(b^*x)-x^*Ax+r^*A^{-1}r,\qquad
q(x)-\|r\|^2/\ell\le\sigma\le q(x).
$$

A última desigualdade usa $0\preceq A^{-1}\preceq I/\ell$.
Primeiro tomamos o vetor inteiro do certificado M192 dividido por
$2^{256}$. Sua coordenada 192 é exatamente 1. Depois propomos $x$ pela
solução central arredondada a um ponto diádico. Avaliamos as duas
desigualdades nas bolas originais, somamos os quadrados dos majorantes
dos módulos dos resíduos e intersectamos os dois intervalos. Assim a
inversão central não exige uma hipótese sobre seu erro. Os extremos
diádicos estão em `sigma_lower` e `sigma_upper`.

Na reconstrução do ensaio M192 sem lacuna, usamos a
[montagem original](../NUMERIA_V186_M192/README.md) com $h=J=192$ e
exigimos igualdade dos metadados da cabeça e de toda a contabilidade.
O quociente no vetor histórico é negativo e intersecta o intervalo
publicado. Os novos limites superiores de $\sigma$ também são negativos.
Isso identifica uma insuficiência do minorante. A desigualdade de
minoração não permite deduzir sinal negativo para $\mathcal W$.
O certificado M192 com $J=193$ continua válido.

Para o caso positivo seja $l$ o extremo inferior de $\sigma$ e
$B=\|x\|+\|r\|/\ell$ arredondado para cima. Então
$\|A^{-1}b\|\le B$. Para quaisquer coordenadas $(d,t)$ ponha
$w=d+A^{-1}bt$. Valem

$$
N[d,t]=w^*Aw+\sigma|t|^2,\qquad
\|d\|^2+|t|^2\le2\|w\|^2+(1+2B^2)|t|^2.
$$

Logo $\gamma=\min(\ell/2,l/(1+2B^2))$, arredondado para baixo,
é um piso de $N$. Fazemos ainda outra Cholesky, agora na matriz
integral de 600 coordenadas com deslocamento
$\delta=\min(\ell/16,\gamma/2)$. Em ambas as paridades vale $\delta=\ell/16$.
A seção 5 mostra como o piso se transfere à cauda infinita.

## 2. Cabeça e cruzado

De agora em diante $h=J=193$. A cabeça $H=E_h^*\mathcal W E_h$
inclui integralmente os graus 384 ou 385. A montagem usa os momentos
refletidos S44 até o grau $768+2p$, com 4096 termos e resto dirigido,
a convolução de contato e o polo assinado. O Gram espacial é integrado
por Gauss–Legendre de ordem $385+p$, exata nos polinômios em cada uma
das 27 peças. Recalculamos a cota espacial $c_0$ com 131072 células e
pesos positivos de Schur. Portanto $R=c_0I-\mathcal A\succeq0$.
A translação de 23 já pertence a $\mathcal A$.

A variável de cabeça é $x$. A cauda $z=(u,d,o)$ contém a faixa baixa
$[193,600)$, as bandas altas $[600,3000)$ e $[3000,6000)$ e o exterior
$[6000,\infty)$. Denote por $P=\mathcal A E_h$ as colunas brutas das
translações e por $\Lambda=K^*\log(t/(2\pi))K$ a forma logarítmica.
O cruzado principal é $V=\Lambda_{Qh}-P_Q+D_{\rm fr}$. Para graus
$n>m$ da mesma paridade vale a identidade de S37

$$
\Lambda_{nm}=\frac{\sqrt{(2n+1)(2m+1)}}{(n-m)(n+m+1)}.
$$

O termo $D_{\rm fr}$ vem dos 20 termos $c_k t^{-2k}$ da expansão
da digama. A primitiva $I$ de extremo esquerdo zero dá as entradas de
$\sum c_k(-I^2)^k$ projetadas da cauda para a cabeça, com transposição
para o bloco baixo. Calculam-se as potências **antes** de projetar.
O suporte consiste nos 210 pares
$n=2(193+i)+p$, $m=2(192-l)+p$, $i,l\ge0$, $i+l<20$.
Nenhuma correção dessas entra nas bandas altas ou no exterior.
A auditoria no fim deste texto confere independentemente os pares,
os coeficientes e o sinal.

Seja $g(t)$ o resto após subtrair de $\Re\psi(1/4+it/2)-\log\pi$
o logaritmo e os 20 termos. Obtém-se $\|g K Q_J\|\le\epsilon$ pela
soma de limites para a norma ao quadrado em regiões disjuntas.
Abaixo de 1, a série da digama mostra que sua parte real cresce com
$t$ e Arb verifica os extremos para $\Re\psi+\log 2$. Assim
$|g|\le(11+\sum|c_k|)t^{-40}$ usando $-\log t\le t^{-40}$.
A cota de Poisson $|j_n(at)|\le(at)^n/(2n+1)!!$ e a razão entre
graus sucessivos da paridade menor que $1/2$ dão, com $n=2J+p$,

$$
\epsilon_{<1}^2\le
\frac{4a(2n+1)}{\pi}\left(\frac{a^n}{(2n+1)!!}\right)^2
\frac{(11+\sum|c_k|)^2}{2n-79}.
$$

Nos painéis delimitados por 1, 100, 170, 206, 230 e 242 aplicamos
em $[v,w]$ o quadrado de $C v^{-42}$ multiplicado pela cota do traço
evanescente de S31 em $[0,w]$, válida pois $242a<n$. Cada integral
refere-se apenas ao painel correspondente. Acima de 242 usamos o
quadrado de $C\,242^{-42}$ pela isometria. $C$ é a constante melhorada
da auditoria. A constante antiga reaparece só na comparação.
A norma do cruzado omitido é limitada por $\epsilon+\rho$, onde
$\rho=4ae^a(a/2)^{2J}/(2J)!$ é a cota do polo cruzado de S44.

## 3. Uma perda de cauda menor e o resto logarítmico positivo

Escreva $b_n=4a^2/((2n-1)(2n+3))$ e $D=\operatorname{diag}(b_n)$
na cauda. Pela identidade da primitiva de M31,

$$
I e_n=u_ne_{n+1}-v_ne_{n-1},\qquad
u_n=\frac a{\sqrt{(2n+1)(2n+3)}},\quad
v_n=\frac a{\sqrt{(2n+1)(2n-1)}}.
$$

No subespaço de uma paridade com graus a partir de $m>0$ temos
$\|If\|^2\le b_m\|f\|^2$ por $2(u_n^2+v_n^2)=b_n$ e monotonicidade.
Cada aplicação troca a paridade e diminui o grau mínimo em no máximo
um. Até a ordem necessária a média é zero antes de cada integração,
portanto a primitiva anula-se também no extremo direito. Por extensão
por zero, Plancherel e continuidade,

$$
\int_0^\infty t^{-2k}|Kz|^2dt=\|I^kz\|^2
\le\|z\|^2\prod_{i=0}^{k-1}b_{2J+p-i}.
$$

Usamos esta desigualdade apenas para coeficientes negativos. Uma perda
uniforme suficiente no bloco cauda–cauda é

$$
\tau=\epsilon+\sum_{k=1}^{20}\max(0,-c_k)\prod_{i=0}^{k-1}b_{2J+p-i}.
$$

A parcela $\epsilon$ vem de Cauchy–Schwarz na forma de cauda.
Isso substitui inteiramente $2b_n+\sqrt{b_{2J+p}}/3$ de M192.
O polo da cauda tem perda $\pi_J=0$ no par e
$\pi_J=4ae^a(a/2)^{4J}/((2J)!)^2$ no ímpar pelo resto de Taylor.

Sejam $U_0=K|_{Q_J}$ e $X$ a multiplicação por $t^{-2}$. A diferença
$D-U_0^*XU_0$ é a soma da borda $v_{2J+p}^2|z_J|^2$ e das ligações
$|u_n z_j+v_{n+2} z_{j+1}|^2$. Retemos a borda uma vez e as ligações
inteiras internas a cada uma das três faixas finitas. Seja $T$ essa
soma. As ligações entre faixas e as do exterior são retiradas como
formas positivas inteiras antes da expansão do resolvente.
Para $P_s=(D+sI)^{-1}$, $s>0$, a prova de
[M45](../NUMERIA_V186_M45/PROOF.md) dá

$$
U_0^*(X+sI)^{-1}U_0\succeq(D+sI-T)^{-1}
\succeq P_s+\sum_{k=1}^6P_s(TP_s)^k .
$$

A primeira desigualdade restringe os testes do inverso à imagem de
$U_0$ e usa $U_0^*XU_0\preceq D-T$. A segunda expande
$(I-P_s^{1/2}TP_s^{1/2})^{-1}$ com resto positivo. Subtraindo
$(1+s)^{-1}I$ e integrando com fator $1/2$, na ordem de formas,

$$
Z_6=\tfrac12\sum_{k=1}^6\int_0^\infty P_s(TP_s)^k\,ds,\qquad
S=\Lambda_{QQ}+\tfrac12\log D+\log(2\pi)I-Z_6\succeq0.
$$

A passagem ao limite usa a primitiva em baixa frequência, o domínio
logarítmico em alta e convergência monótona para $-\log D$. Assim a
diagonal em $S$ é a diagonal completa, antes de tomar o piso exterior.
Os modos polinomiais usados como testes pertencem ao domínio do operador
logarítmico, pois suas transformadas decaem como $O(1/t)$ no infinito e
são limitadas na origem. A identidade com as colunas vale no domínio de
forma por polarização.

No diagnóstico histórico calculamos $S$ com $J=192$ e sondamos a parte
baixa do vetor antigo. Seja $r$ o primeiro vetor canônico da faixa
histórica $[192,600)$, correspondente a $e_{384+p}$. A avaliação $u^*S_{ll}u$ e a expressão
$2\Re(u^*S_{ll}r)-r^*S_{ll}r$ localizam a perda. Não é lícito
adicioná-las à matriz reduzida sem controlar os outros blocos. A seguir
fazemos esse controle.

## 4. Reservas e recuperação conjunta

Reservamos $2s$ na cauda, $s=2^{-30}$. Um $s$ absorve o cruzado
omitido por
$2(\epsilon+\rho)\|x\|\|z\|\le e\|x\|^2+s\|z\|^2$,
$e=(\epsilon+\rho)^2/s$. O outro $s$ permanece como piso.
A aplicação de $\epsilon$ no cruzado controla um bloco distinto de
$\tau$. A matriz de referência para a cauda é a diagonal

$$
d_j=-\tfrac12\log b_{2j+p}-\log(2\pi)-c_0-\pi_J-\tau-2s
$$

mais $Z_6$ nas três faixas finitas, com blocos $W_l,W_b$ para a faixa
baixa e a soma das duas altas. No exterior usamos $fI$, onde $f$ é um
limite inferior de $d_{6000}$, por monotonicidade. As duas bandas altas
têm pisos e pivôs LDL positivos. Não invertemos $W_l$.

Considere as sínteses de Legendre $U$ nos 864 índices $[193,1057)$ e
$F$ nos 96 índices $[193,289)$. Na cauda ponha
$Z=Q_J R U$, $C=U^*RU$, $T_S=SF$, $S_F=F^*SF$. Pelas desigualdades
para $R[z-Uw]$ e $S[z-Ft]$, somadas,

$$
R[z]+S[z]\ge
2\Re\langle z,T_S t+Zw\rangle -t^*S_Ft-w^*Cw .
$$

Os espaços de teste podem ter índices comuns porque as duas formas
positivas são parcelas distintas. No bloco baixo $T_S$ usa a matriz
logarítmica exata com subtração da diagonal
$-\tfrac12\log D-\log(2\pi)I$ e de $Z_6$.
Nas bandas altas e no exterior $T_S=\Lambda_{QF}$ nas respectivas linhas,
pois $Z_6$ não liga blocos e a diagonal não contribui.

Para $\xi=(t,w)$ fixo, completando o quadrado nas bandas altas, perdemos
$\|V_bx+T_{S,b}t+Z_bw\|^2_{W_b^{-1}}$. Defina a soma dos dois Grams

$$
\begin{pmatrix} D_b&X_b^*\\ X_b&B_b\end{pmatrix}
=[V_b,T_{S,b},Z_b]^*W_b^{-1}[V_b,T_{S,b},Z_b].
$$

As colunas estão nessa ordem, com o primeiro bloco de tamanho 193.
No exterior a coluna é
$\Lambda_{oh}x+\Lambda_{oF}t-P_ox+Z_ow$.
Se $L$ majora o Gram conjunto de $[\Lambda_{oh},\Lambda_{oF}]$,
para $y>0$, $\alpha=(1+y)/f$ e $\beta=(1+1/y)/f$, a perda é no máximo

$$
\alpha\|P_ox-Z_ow\|^2+\beta\,(x,t)^*L(x,t).
$$

É uma única aplicação de Young após usar o piso exterior. O Gram angular
$L$ de S44 usa conjuntamente os 289 graus, começa no grau $12000+p$,
tem ordem 20 e parâmetro interno $1/64$. Esse parâmetro é distinto de
$y$. A rotina limita o resto da série geométrica do denominador pela
separação de graus e controla os momentos de Hankel por interseção das
cotas racionais com os valores de Hurwitz em Arb. A majoração conjunta
preserva o termo misto $L_{Fh}$.

Escreva $A_o=P_o^*P_o$, $E=Z_o^*Z_o$ e $K_o=Z_o^*P_o$.
Por $Z_o=-(\mathcal A U)_o$,

$$
K_o=(\mathcal A U)_{<6000}^*P_{<6000}-(\mathcal A U)^*P.
$$

Para $A_o,E$ subtraem-se dos Grams espaciais totais as linhas brutas
até 5999 inclusive, desde o índice zero. A recorrência espacial da
[M192](../NUMERIA_V186_M192/README.md) é usada até o índice 1056.
A montagem verifica a concordância com o Gram de Gauss da cabeça, com
a convolução de contato e com a transposta das $193\times864$ entradas
comuns. Nunca subtraímos linhas com o logaritmo já incorporado no cálculo
por Parseval.

Reunindo os termos, na ordem $(t,w)$, definimos

$$
M=B_b+\operatorname{diag}(S_F+\beta L_{FF},\,C+\alpha E),\qquad
Y=\left[X_b+\binom{\beta L_{Fh}}{-\alpha K_o},
             \ -[T_{S,l},Z_l]^*\right].
$$

A parte variável é $-\xi^*M\xi-2\Re(\xi^*Y(x,u))$.
A Cholesky de $M$ é positiva. Tomamos $\xi=-M^{-1}Y(x,u)$ e obtemos

$$
N=
\begin{pmatrix}
H-D_b-\alpha A_o-\beta L_{hh}-eI & V_l^*\\
V_l & W_l
\end{pmatrix}
+Y^*M^{-1}Y .
$$

A eliminação é uma desigualdade para todo $\xi$ e toda cauda, antes da
escolha do máximo. O sinal negativo no segundo bloco de $Y$ e o sinal
de $K_o$ são essenciais. O bloco de translação de 832 testes deslocados
é obtido por restrição aos índices $[193,1025)$, sem os testes de $S$.
Para comparar os testes intermediários na direção histórica usamos o
mesmo Gram $L$ e restringimos os coeficientes. As parcelas de $M$ são
semidefinidas positivas com fatores estritamente positivos. Assim o
núcleo de $M$ é independente de $y>0$ pela interseção dos núcleos.
A Cholesky da métrica completa para $y=1/128$ garante a positividade
também para $1/64$ e suas restrições principais.

A escolha de $y$ usa a direção histórica e os coeficientes obtidos para
$1/64$. Escolhe-se entre $y=2^k$, $-20\le k\le10$, o menor extremo superior do custo variável
$(y\|P_ox-Z_ow\|^2+(x,t)^*L(x,t)/y)/f$. O verificador exige que esse
extremo fique abaixo dos outros limites inferiores para os coeficientes
fixos. Depois refazemos a otimização
matricial e a certificação em todas as direções no parâmetro escolhido.
Nenhuma melhoria escalar é adicionada a $N$.

## 5. Passagem ao piso físico e aritmética

Por construção, para toda a cauda no domínio da forma,

$$
\mathcal W[E_hx+z]\ge s\|z\|^2+N[x,u]
\ge s\|z\|^2+\delta(\|x\|^2+\|u\|^2)
\ge\min(s,\delta)(\|x\|^2+\|z\|^2).
$$

Os dois deslocamentos certificados são menores do que $s$.
A contabilidade não soma o Gram exterior de uma etapa anterior,
não utiliza uma segunda reserva para cada banda e não trata a
correção de fronteira como perda em norma. As linhas da cabeça e os
testes são recalculados com 1152 e 3584 bits respectivamente. A cabeça
usa 2432 bits, a montagem reduzida 768, os resíduos 1536 e a verificação
de pisos 3072. As subrotinas herdadas podem elevar internamente a
precisão, por exemplo na âncora de Bessel.

Para as matrizes de 599 e 600 coordenadas tome a parte triangular
inferior do ponto médio e reflita-a, formando $B_0$ simétrica. Se a
matriz exata $N_0$ está nas bolas e
$\eta\ge\max_i\sum_j |(N_0-B_0)_{ij}|$, a simetria dá
$N_0\succeq B_0-\eta I$. O programa exige Cholesky de
$B_0-(\eta+\text{deslocamento})I$ em blocos de até 16 coordenadas
com complementos dirigidos. Para as métricas auxiliares a Cholesky
atua sobre as próprias bolas. Todos os testes de positividade exigem
extremo inferior estritamente positivo.

Os efeitos locais na direção histórica mantêm $J=193$ e os vetores
fixos. Primeiro substituímos a perda clássica por $\tau$ trocando
$\epsilon$ pelo valor antigo no mesmo corte. Depois substituímos
essa constante no bloco baixo e no erro misto. Por fim mudamos $s$
nos termos $-2s\|u\|^2-e\|x\|^2$. O valor assinado de
$2\Re(u^*D_{\rm fr}x)$ aparece separadamente. Essas diferenças diretas
não incluem a resposta das bandas eliminadas nem uma nova minimização.

## Auditoria independente dos momentos e da digama

### Momentos reais e arredondamento

Partimos da identidade real de momentos indicada no pedido, motivada
pelo Apêndice A.2 de Mandl. Para $j\ge1$, defina

$$
I_j=\int_0^\infty\frac{u^{2j-1}}{e^{2\pi u}-1}\,du
=\frac{\Gamma(2j)\zeta(2j)}{(2\pi)^{2j}}
=\frac{|B_{2j}|}{4j}.
$$

A expansão do denominador em exponenciais positivas permite integrar
termo a termo por Tonelli. A última igualdade segue da fórmula de Euler
para os valores pares da zeta. A variável de integração é real e
positiva em toda a prova. A aplicação ao argumento complexo da
digama será feita pela fórmula de Binet.

A auditoria reconstrói $B_0,\ldots,B_{44}$ pela soma racional
$\sum_{l=0}^n(-1)^l l!\,{n\brace l}/(l+1)$, com números de Stirling
de segunda espécie. A função geradora exponencial dessa soma é
$\sum_l(-1)^l(e^x-1)^l/(l+1)=x/(e^x-1)$. Assim $B_1=-1/2$.
Conferimos todos esses números contra a recorrência de S41.

Os 22 momentos também são calculados sem números de Bernoulli.
Para $s=2j$, tome $a_m=(m+1)^{-s}$ e $\Delta a_m=a_m-a_{m+1}$.
A representação de Laplace dá

$$
\Delta^q a_0=\frac1{\Gamma(s)}
\int_0^\infty e^{-v}(1-e^{-v})^q v^{s-1}\,dv\in[0,1].
$$

Somando a série geométrica dentro da integral obtém-se a transformação
de Euler

$$
(1-2^{1-s})\zeta(s)=\sum_{q=0}^\infty 2^{-q-1}\Delta^q a_0.
$$

Depois dos termos $q=0,\ldots,191$, o resto pertence a
$[0,2^{-192}]$. O código adiciona uma bola de centro e raio
$2^{-193}$ antes da divisão por $1-2^{1-s}>0$. Com 768 bits,
multiplica o resultado por $(s-1)!/(2\pi)^s$. O intervalo final deve
conter o recinto Arb do racional $I_j$, com raio menor que
$2^{-180}I_j$. Há ainda um confronto com as funções gama e zeta de Arb.
Os extremos guardados são diádicos arredondados para fora.

### Coeficientes de S41

Ponha $z=1/4+it/2$, $t\ge1$. Vale

$$
\psi(z)=\log z-\frac1{2z}
-2\int_0^\infty\frac{u}{(u^2+z^2)(e^{2\pi u}-1)}\,du,
\qquad \Re z>0.
$$

Na expansão de $\Re\psi(z)-\log(t/2)$ até a ordem $k$, o coeficiente
de $t^{-2j}$ é

$$
c_j=\frac{(-1)^{j+1}4^j}{2j}B_{2j}(1/4).
$$

Para ver a identidade, expanda a parte elementar
$\tfrac12\log(1+x)-2x/(1+x)$, com $x=1/(4t^2)$, e cada termo
$-B_{2l}/(2l z^{2l})$ obtido por integração da série geométrica
finita de Binet. A contribuição elementar é
$(-1)^{j-1}(1/(2j)-2)/4^j$. As demais somam

$$
\sum_{l=1}^j
\frac{(-1)^{j+1}4^l B_{2l}}{2l\,4^{j-l}}
\binom{2j-1}{2l-1}.
$$

São precisamente os termos de $B_{2j}(1/4)$ após multiplicação
pelo fator indicado. A auditoria calcula diretamente o polinômio
de Bernoulli e compara os coeficientes racionais com os de S41
para cada truncamento $1\le k\le20$. Em particular $c_1=-1/24$.

### Resto uniforme melhorado

Seja $R_k(t)$ a diferença entre $\Re\psi(z)-\log(t/2)$ e a soma dos
$k$ termos. Provamos
$|R_k(t)|\le(C_e+C_s+C_i)t^{-2k-2}$. As três parcelas têm origens
distintas.

A soma dos módulos dos restos elementares de $\tfrac12\log(1+x)$ e
$-2x/(1+x)$ é limitada por
$[1/(2k+2)+2]x^{k+1}$, logo
$C_e=[1/(2k+2)+2]/4^{k+1}$.

Para o termo de ordem $l$ em $z^{-2l}$, use $w=1/(2t)$ e expanda
$\Re(1-iw)^{-2l}$ até o grau $2(k-l)+1$. Os termos ímpares têm
parte real nula. A derivada de ordem $m=2(k-l+1)$ tem módulo
no máximo $(2l)_m$ no eixo real, pois $|1-iw|\ge1$.
O resto de Taylor é limitado por
$\binom{2k+1}{2l-1}w^m$. Como
$4^l |B_{2l}|/(2l)=2\cdot4^l I_l$, resulta

$$
C_s=\sum_{l=1}^k 2\cdot4^l I_l
\frac{\binom{2k+1}{2l-1}}{4^{k+1-l}}.
$$

O resto exato da expansão finita de $(z^2+u^2)^{-1}$ é
$(-1)^k u^{2k}/[z^{2k}(z^2+u^2)]$. Escreva $d=1/4$, $y=t/2$
e $v=y^{-2}$. Então

$$
\frac{|z^2+u^2|^2}{y^4}
=1+2(d^2-u^2)v+(d^2+u^2)^2v^2.
$$

Minimizando o quadrático para $v\ge0$, obtemos
$y^2/|z^2+u^2|\le1$ se $u\le d$. Para $u>d$ o limite é
$(d^2+u^2)/(2du)=2u+1/(8u)\le2u+1/2$.
Em ambos os casos, para $\lambda=(k+1)/3>0$,

$$
\frac{t^2}{|z^2+u^2|}\le4+8u
\le4+4\lambda+4u^2/\lambda .
$$

Usando $|z|^{-2k}\le4^kt^{-2k}$, a integral do módulo do resto
de Binet envolve apenas os momentos reais $I_{k+1},I_{k+2}$ e dá

$$
C_i=2\cdot4^k\big[(4+4\lambda)I_{k+1}
+4I_{k+2}/\lambda\big].
$$

A auditoria também recompõe o limite antigo de S41 por aritmética
racional e verifica a melhoria estrita para cada $k=1,\ldots,20$.
Para $k=20$, a constante passa de aproximadamente $5{,}84176\cdot10^{38}$
para $1{,}41412\cdot10^{30}$, uma razão de $2{,}42072\cdot10^{-9}$.
Esta é a razão entre constantes de resto uniforme. A estimativa da norma
inteira inclui ainda a contribuição das frequências abaixo de 1.
Nos painéis acima de 1 e no exterior substitui-se a constante anterior
uma única vez. O regime de Poisson abaixo de 1 continua com os mesmos
coeficientes.

### Verificação da fronteira de S44

Para cada grau de cauda n partimos de $P_n$ e aplicamos a primitiva
unitária $P_m\mapsto(P_{m+1}-P_{m-1})/(2m+1)$ quarenta vezes sem
projeções intermediárias. A cada passo par $2j$ ponderamos a coluna
por $c_j(-a^2)^j$, onde a é a semilargura física. A ortogonalidade
garante o anulamento dos termos de borda nas primitivas sucessivas
até esta ordem. A extensão por zero e a transformada de Fourier
justificam assim o sinal $(-1)^j$. A projeção final guarda os graus
de cabeça. Com $n=2(J+i)+p$, $m=2(h-1-l)+p$, é necessário
$i+l<20-(J-h)$. A soma racional e o conjunto de posições são confrontados
com a recorrência por primitivas duplas de S44. A normalização
$\sqrt{(2n+1)/(2m+1)}$ é verificada também pelo quociente das duas
raízes. Em cada paridade há 210 entradas para $(h,J)=(192,192)$,
190 para $(192,193)$ e 210 para $(193,193)$. Esses cálculos conferem
as mesmas entradas físicas e não geram débitos adicionais.
