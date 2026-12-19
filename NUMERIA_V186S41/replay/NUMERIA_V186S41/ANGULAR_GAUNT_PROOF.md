# Coeficientes angulares exatos e compressão do multiplicador inverso

## Gaunt, Casimir e translações

Na convenção de Condon–Shortley, sejam $Y_\ell^m$ os harmônicos
esféricos ortonormais. O coeficiente de Gaunt é
$$
\int_{S^2} Y_a^xY_b^yY_c^z\,d\Omega=
\sqrt{\frac{(2a+1)(2b+1)(2c+1)}{4\pi}}
\begin{pmatrix}a&b&c\\0&0&0\end{pmatrix}
\begin{pmatrix}a&b&c\\x&y&z\end{pmatrix}.
$$
Na fatia axial, $Y_n^0=\sqrt{(2n+1)/(4\pi)}\,P_n$, e portanto
$$
\int_{-1}^{1} P_a(y)P_b(y)P_c(y)\,dy
=2\begin{pmatrix}a&b&c\\0&0&0\end{pmatrix}^{\!2}.
$$
O código verifica as condições triangulares e $\sum m_i=0$ na
fórmula de Racah para índices inteiros. O símbolo é representado
por um sinal e um quadrado racional exatos. Na fatia axial, a soma
dos graus precisa ser par para contribuição não nula. O coeficiente
de Clebsch–Gordan é obtido pela troca de sinal do último índice
magnético e pelo fator $(-1)^{a-b+M}\sqrt{2c+1}$.
O JSON registra os exemplos, verificações racionais de norma e
integrações independentes de produtos de polinômios. Cinco testes
usam regra de Gauss–Legendre com nós e pesos Arb. Cada ordem $s$
satisfaz $2s-1\ge a+b+c$, de modo que a regra é exata para o produto.
[Fórmula de Racah e relações](https://dlmf.nist.gov/34.2) ·
[Integral de Gaunt](https://dlmf.nist.gov/34.3)

O Casimir esférico $J^2$ atua por $\ell(\ell+1)$ e
$$
J_\pm Y_\ell^m=\sqrt{(\ell\mp m)(\ell\pm m+1)}\,Y_\ell^{m\pm1}.
$$
Daí $[J^2,J_\pm]=0$, $[J_z,J_\pm]=\pm J_\pm$ e
$[J_+,J_-]=2J_z$. Esses operadores mudam $m$ dentro de um
grau $\ell$. Na base física $e_n(x)=\sqrt{(2n+1)/(2a)}P_n(x/a)$,
o Casimir axial é $\mathcal C=-\partial_x((a^2-x^2)\partial_x)$,
de autovalor $\lambda_n=n(n+1)$. A multiplicação por $x/a$
sobe e desce o grau pela recorrência de Legendre. O elemento
$\langle e_m,M_{P_j}e_n\rangle$, onde $P_j$ é avaliado em
$x/a$, é $\sqrt{(2m+1)(2n+1)}$ vezes o quadrado do símbolo axial.
O comutador com $\mathcal C$ multiplica esse elemento por
$\lambda_m-\lambda_n$. Isso explica a estrutura de banda
triangular de uma multiplicação polinomial e a paridade associada.

Uma translação aritmética comprimida integra sobre a interseção
de dois intervalos transladados. Os polinômios podem ser
reexpandidos após um mapa afim, e os produtos são então integráveis
por coeficientes exatos ou por Gauss–Legendre na sobreposição.
As regras de seleção anteriores valem para os produtos na variável
recentrada, e não eliminam as entradas da translação física.
Por exemplo, em $[-1,1]$, a soma das translações truncadas
por $\pm\tfrac12$ da função constante dá $1+1_{[-1/2,1/2]}$.
É par e tem infinitos coeficientes pares não nulos, pois
um polinômio finito não pode assumir duas constantes distintas
em subintervalos abertos. O JSON registra cruzados exatos de
graus 2, 4, 6 e 8. A parte fraca do comutador de uma translação
com o Casimir recebe também o fator $\lambda_m-\lambda_n$;
uma translação de um polinômio pode ter saltos e requer cuidado
se usada no domínio forte do Casimir.

## Inversas quadráticas na base física

Se $K$ é a isometria de Fourier por paridade e $P_{\!K}=KK^*$,
o cálculo de formas, para $f,g$ com $MKf,MKg\in L^2$, dá
$$
\langle MKf,MKg\rangle-
\langle K^*MKf,K^*MKg\rangle
=\langle MKf,(I-P_{\!K})MKg\rangle,\qquad M=t^{-2}.
$$
O análogo para $K(x)=(x,x)/\sqrt2$ e $M=\mathrm{diag}(1,2)$
já tem os escalares $5/2$ e $9/4$, com diferença $1/4$.
No problema Legendre, há uma condição adicional útil. Para $f$
com momentos de graus 0 e 1 nulos, $Bf=-I^2 f$, sendo $I$ a
primitiva à esquerda em $[-a,a]$. A dupla primitiva e sua
derivada se anulam nos dois extremos. Assim seu prolongamento
por zero tem $-\partial_x^2 Bf=f$, sem termos de bordo, e
$KBf=t^{-2}Kf$. Portanto o defeito de imagem é zero nessas
formas. Quando os momentos através do grau 3 se anulam, $Bf$
também tem momentos de graus 0 e 1 nulos, por integração por
partes duas vezes. Nesse caso a segunda aplicação é legítima
em $L^2$, e a igualdade vale antes de comprimir outra vez
para a cauda.

O projetor do corte físico introduz outro termo. Escreva
$Q=Q_{1050}$ em paridade fixa, $P_H=I-Q$ e
$n_0=2100+p$. As fórmulas de primitiva de Legendre dão
$$
\langle e_{n-2},B e_n\rangle
=-\frac{a^2}{(2n-1)\sqrt{(2n-3)(2n+1)}} ,
$$
com entradas apenas nos graus $n-2,n,n+2$. Os momentos
de todo vetor de $Q$ satisfazem a premissa anterior. Portanto
$$
Q K^* t^{-4} K Q-(Q B Q)^2
=Q B P_H B Q
=\frac{a^4}{(2n_0-1)^2(2n_0-3)(2n_0+1)}
\lvert e_{n_0}\rangle\langle e_{n_0}\rvert.
$$
A identidade do meio pode ser lida como $(P_H BQ)^*(P_H BQ)$,
evitando aplicar $B$ fora do seu domínio quando se discute um
corte menor. O coeficiente da S41 é positivo nas duas paridades.
O código exporta os racionais exatos e seus recintos diádicos
a 256 bits. Replica o defeito diretamente por integração
polinomial racional em seis cortes pequenos.
[Recintos e controles exatos](GAUNT_CLEBSCH_GORDAN.json)

## Controle independente do termo em $t^{-4}$

Para $z=1/4+it/2$, $t\ge1$, a fórmula de Binet com duas
correções Bernoulli dá
$$
\psi(z)=\log z-\frac1{2z}-\frac1{12z^2}+\frac1{120z^4}
-2\int_0^\infty\frac{u^5\,du}{z^4(u^2+z^2)(e^{2\pi u}-1)} .
$$
Para $0\le u\le t/4$, temos $|z|^4\ge t^4/16$,
$|u^2+z^2|\ge t^2/8$ e $\int_0^\infty u^5/(e^{2\pi u}-1)\,du=1/504$.
Essa parte do resto é no máximo $(32/63)t^{-6}$. Para $u\ge t/4$,
use $|u^2+z^2|\ge t/4$ e $(e^{2\pi u}-1)^{-1}\le(4/3)e^{-2\pi u}$.
Integrar o polinômio vezes a exponencial e aplicar
$t^j e^{-\pi t/2}\le (j/4)^j$, com $\pi>3$ e $e>8/3$, dá
o segundo teto
$$
\frac{512}{3t^6}\sum_{k=0}^5
\frac{\binom5k k!}{4^{5-k}6^{k+1}}
\left(\frac{6-k}{4}\right)^{6-k}.
$$
Ponha $y=1/(4t^2)$. Nas quatro parcelas reais explicitas, as contribuições
de ordem $t^{-4}$ são, respectivamente, $-1/64$, $1/8$, $-1/4$ e $2/15$,
com soma $-7/960$. Para verificar os restos, expanda
$\tfrac12\log(1+y)$ até $y^2$ e
$-(2t^2(1+y))^{-1}$ até $y$. Expanda também
$(1-y)/(3t^2(1+y)^2)$ até $y$ e
$2(1-6y+y^2)/(15t^4(1+y)^4)$ até a constante. Os quatro erros
são dominados por $t^{-6}$ vezes $1/384$, $1/32$, $5/48$ e $1/3$.
Assim
$$
\left|\Re\psi(1/4+it/2)-\log(t/2)+\frac1{24t^2}+\frac7{960t^4}\right|
\le \frac{24119341}{10450944\, t^6}.
$$
Os cinco pontos de controle Arb usam a digama diretamente. O termo
$t^{-4}$, se incluído em um piloto, deve usar a primitiva compacta
iterada no espaço físico ou incorporar o defeito do corte calculado acima.
