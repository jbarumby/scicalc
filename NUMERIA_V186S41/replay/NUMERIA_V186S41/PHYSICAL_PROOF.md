# Controle arquimediano dos pilotos físicos em $N=1050$

## Emenda de ordem alta da digama

Ponha $z=1/4+it/2$ e $k=12$. Na fórmula de Binet para $\psi(z)$,
expanda $1/(z^2+u^2)$ em $k$ termos geométricos, conservando o
resto algébrico exato $(-1)^k u^{2k}/[z^{2k}(z^2+u^2)]$.
Após integração, os termos obtidos são $-B_{2j}/(2jz^{2j})$
para $1\le j\le k$. Para $t\ge1$, $|z|^2\ge t^2/4$. Em
$u\le t/4$, o módulo de $z^2+u^2$ é pelo menos $t^2/8$.
A estimativa
$$
\int_0^\infty\frac{u^{2k+1}\,du}{e^{2\pi u}-1}
=\frac{(2k+1)!\,\zeta(2k+2)}{(2\pi)^{2k+2}}
\le\frac{2(2k+1)!}{6^{2k+2}}
$$
controla essa faixa. Em $u>t/4$, o módulo de $z^2+u^2$
é pelo menos $t/4$ pela parte imaginária, e
$(e^{2\pi u}-1)^{-1}\le(4/3)e^{-6u}$.
A desigualdade $t\le4u$ permite usar
$\int_0^\infty u^{2k+2}e^{-6u}du=(2k+2)!/6^{2k+3}$.
Assim, o módulo do resto de Binet é limitado por
$$
4^k\left(\frac{32(2k+1)!}{6^{2k+2}}+
\frac{128(2k+2)!}{3\cdot6^{2k+3}}\right)t^{-2k-2}.
$$

Com $x=1/(4t^2)$, as parcelas reais elementares são
$\frac12\log(1+x)$ e $-2x/(1+x)$, cujos restos após ordem $k$
somam no máximo $[1/(2k+2)+2]x^{k+1}$.
Para o termo de Bernoulli de ordem $j$, escreva
$b_j=(-1)^{j+1}4^jB_{2j}/(2j)$. A parte real tem a forma
$b_jt^{-2j}\sum_{h\ge0}(-1)^h\binom{2j+2h-1}{2h}x^h$.
Retenha $0\le h\le k-j$. Como $x\le1/4$, a soma absoluta
restante obedece a
$$
\sum_{h\ge k-j+1}\binom{2j+2h-1}{2h}x^h
\le (4x)^{k-j+1}(1-1/2)^{-2j}.
$$
Isso fornece $|b_j|4^j t^{-2(k+1)}$ para a parcela completa.
Logo os coeficientes $a_j$ de $\alpha(t)-\log(t/(2\pi))$
em potências $t^{-2j}$ e a constante $C$ do resto são
racionais e obtidos pelas fórmulas acima. Em particular,
$a_1=-1/24$. O JSON contém os racionais completos.

Para um modo $e_n$ da cauda, a ortogonalidade polinomial implica
que a primitiva iterada $I^{2j}e_n$, iniciada em $x=-a$, e suas
derivadas até ordem $2j-1$ se anulam nos dois extremos quando
$n\ge2j$. A extensão por zero satisfaz
$K((-1)^j I^{2j}e_n)=t^{-2j}Ke_n$. Repetir a recorrência da
primitiva de Legendre confina os graus a $[n-2j,n+2j]$.
Logo cada termo até $j=k$ tem cruzado exatamente nulo
entre as cabeças ensaiadas e $Q_{1050}$. O multiplicador
atua aqui por adjunção sobre a cauda.

Em $0<t\le1$ o resto é limitado em módulo por
$(11+\sum_{j=1}^k|a_j|)t^{-2k}$, pela monotonicidade da digama
real vertical e $|\log t|\le t^{-1}$.
Aplica-se a cota Poisson
$\sum_{n\ge n_0,\ n\equiv p\ (2)}|Ke_n(t)|^2\le2c t^{2n_0}$,
$n_0=2100+p$, com
$c=2a(2n_0+1)(a^{n_0}/(2n_0+1)!!)^2/\pi$.
Entre 1 e 1000 usa-se a concentração evanescente autenticada da V85
e a cota $C$. A partir de 1000 usa-se
$C\,1000^{-2k-2}$ com a isometria de $K$.
A norma do produto desse resto com $KQ_{1050}$ fica abaixo de
$1,0208\cdot10^{-60}$ nos dois setores.

## Verificação física

O símbolo e a forma arquimediana são os mesmos da S37.
A quadratura Arb de cabeça usa os polinômios exatos de correlação de
Legendre e a representação da digama por translação. O quociente no
início do intervalo é regularizado pela ortogonalidade. A cauda
escalar da integral de digama na cabeça é integrada por
$2(\operatorname{atanh}(e^{-a})+\arctan(e^{-a}))$.
Na matriz da cabeça, o polo é incluído como posto um
com sinal da paridade. No cruzado, a norma do polo é
majorada uma vez pela S31. A cota de $T$ é reaproveitada
da S37, com a parte capturada da cauda contendo 1024 graus por
paridade e a mesma separação física em frequência.

Para o cruzado $C$, compute $C_0$ nas 1024 linhas mantendo
subtração da parcela aritmética de cada resposta logarítmica antes
de formar o Gram. No restante, Parseval dá o Gram espacial por
subtração das primeiras coordenadas da norma espacial exata.
A correção angular fornece $G_L$ como cota de Löwner
ao Gram logarítmico restante. Denotando o Gram espacial restante
por $G_A$ e o Gram capturado de $C_0$ por $G_C$, a cota dirigida de
$C^*T^{-1}C$ é
$$
G=(1+\nu)\left[\frac{G_C}{d_a}
+\frac{(1+y)G_A+(1+1/y)G_L}{d_b}\right]
+(1+1/\nu)\frac{(\epsilon+\epsilon_{\rm polo})^2}{d_a}I.
$$
Aqui $T\succeq d_aQ_a+d_bQ_b>0$, $y=1/64$ e $\nu=1/256$.
Young só combina parcelas da região residual e os erros
remanescentes da digama e do polo. O termo da potência 23
fica incluído precisamente uma vez entre as translações.

Para cada prefixo usa-se uma busca dirigida de $\sigma>0$
verificando Cholesky de $H-G-\sigma I$. Assim o valor publicado é
um piso espectral. Como $C^*C\preceq d_bG$, a congruência exata
do Schur dá o piso físico
$\min(\sigma,d_a)/(1+\sqrt{d_b\|G\|}/d_a)^2$.
Na dimensão máxima, uma fatoração de ponto médio propõe um
pré-condicionador triangular diádico. A prova de sua congruência
é feita separadamente por discos de Gershgorin dirigidos.
O quociente de Rayleigh da coluna proposta é o de uma
direção explicitamente avaliada no minorante de Schur.

O controle da S38 preserva os pesos geométricos e a
desigualdade de Cauchy–Schwarz que cobria os termos cruzados.
Aqui ele é recalculado com a mesma cabeça, os mesmos Grams
espaciais e o novo resto da digama, para isolar a comparação
do orçamento logarítmico. Esse controle é distinto de um
replay histórico da S39, que requer o pacote autenticado.
