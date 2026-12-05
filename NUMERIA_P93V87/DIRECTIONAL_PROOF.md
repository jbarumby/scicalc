# Localização direcional para a janela de 23

A tabela autenticada da V86 fornece um majorante positivo $d(t)$ para o déficit do símbolo deslocado acima de $T=4500$. Fixe uma das paridades em $L^2([-a,a])$. A transformada $F$ restrita a $t\ge0$ incorpora o fator $1/\sqrt\pi$, de modo que $F^*F=I$. Em um conjunto de células $J$, escreva $B_J=\sqrt{d}\,F|_J$ e $D_J=B_J^*B_J$. Pode-se incorporar um fator residual positivo na definição de $B_J$. Em particular, a localização ordinária usa $k/(k-1)$ depois de aplicar Young com fator $k$. Todas as projeções abaixo são ortogonais. [Tabela e replay V86](../NUMERIA_P93V86/README.md) · [Orçamento V85](../NUMERIA_P93V85/PRIME23.md)

## Limite global com dois grupos

Separe os grupos de frequência em ordinário $Y$ e excepcional $X$. Seja $G:\mathbb C^r\to L^2(X)$ uma isometria com colunas dadas pelas funções de frequência a retirar. Com $K=B_XB_X^*$ e $A=G^*KG$, suponha que $A\succeq\lambda I$, $\lambda>0$. Defina

$$
P_U=B_X^*G A^{-1}G^*B_X,\qquad Q_U=I-P_U.
$$

Isso projeta sobre $U=\operatorname{ran}(B_X^*G)$ e seu complemento. Para a localização final, tome $P$ sobre $\operatorname{ran}P_{600}+U$ e $Q=I-P$. Assim $Q\preceq Q_U$. Equivalentemente, as novas direções pertencem a $Q_{600}U$, que se soma ortogonalmente aos modos antigos. O argumento de norma usa o projetor maior $Q_U$ e evita formar o núcleo cruzado de $P_{600}$.

Suponha $\|B_YB_Y^*\|\le c_Y$, $\|B_YB_X^*\|\le b_0$ e $\operatorname{tr}K-\operatorname{tr}A\le r_X$. Escreva $F_{12}=G^*K|_{G^\perp}$ e $D_{22}=K|_{G^\perp}$, com a última expressão significando a compressão. A positividade de $K$ implica $F_{12}F_{12}^*\preceq\|D_{22}\|A$ por Cauchy–Schwarz da forma positiva. O traço dá $\|D_{22}\|\le r_X$. A identidade cruzada é

$$
B_YQ_UB_X^*=B_YB_X^*(I-GA^{-1}G^*K).
$$

Nas coordenadas $G\oplus G^\perp$, o fator à direita é $\begin{pmatrix}0&-A^{-1}F_{12}\\0&I\end{pmatrix}$. Como $\|A^{-1}F_{12}\|^2\le r_X/\lambda$, a norma do bloco misto é no máximo $b_0\sqrt{1+r_X/\lambda}$. A identidade retém o sinal da subtração do projetor. Também

$$
\operatorname{tr}(B_XQ_UB_X^*)=\operatorname{tr}K-\operatorname{tr}(A^{-1}G^*K^2G)
\le\operatorname{tr}K-\operatorname{tr}A.
$$

A última desigualdade segue de $G^*K^2G=A^2+F_{12}F_{12}^*$. Os limites dos três blocos majoram a forma quadrática no espaço de frequência por uma matriz escalar de ordem dois. Portanto, basta verificar em cada paridade

$$
c\ge\max(c_Y,r_X),\qquad
(c-c_Y)(c-r_X)\ge b_0^2(1+r_X/\lambda)
$$

para obter $Q(B_Y^*B_Y+B_X^*B_X)Q\preceq cQ$. Os limites de Hilbert–Schmidt da fase corrigida são aplicados a $B_YB_X^*$, o bloco sem projeção na identidade. Não basta aplicá-los diretamente ao bloco projetado.

Na implementação, escreva $R=B_YB_X^*$ e $G_\perp=I-GG^*$. A mesma identidade permite usar a cota menor

$$
\|B_YQ_UB_X^*\|\le \|R G_\perp\|+\|RG\|\,\|A^{-1}F_{12}\|.
$$

Subtrair a média de frequência nos blocos excepcionais limita a primeira norma por uma variância do núcleo em cada linha. Para a segunda, a cota sem projeção continua válida. O replay com os três blocos excepcionais dá $c_Y<1{,}891060$ para os fatores ordinários escolhidos. Com fator excepcional de cabeça $13/12$, o peso residual excepcional é 13 e a comparação mista dá $c\le1{,}948139<49/25$. Com $11/10$, ela dá $c\le1{,}925246$. Esses testes controlam o complemento para a tabela superior original. A obstrução abaixo vale para suas respectivas cabeças. [Replay da localização](localization.py)

## Médias de célula e débito excepcional

Há uma estimativa alternativa sem verificar $\lambda$. Inclua em $U$ o adjunto de cada indicador normalizado das células excepcionais, de comprimento $h=1/16$. Se $G$ contém todos esses indicadores unitários, então $G^*B_XQ=0$. A projeção $GG^*$ calcula médias de célula. A desigualdade de Poincaré em cada célula e Plancherel da derivada em frequência dão

$$
\|(I-GG^*)B_Xf\|^2\le \frac{h^2}{\pi^2}\max_X d\int_{0}^{\infty}|(Ff)'(t)|^2dt
\le \frac{h^2a^2}{\pi^2}\max_X d\,\|f\|^2.
$$

A derivada tem norma igual à transformação de $xf$, que tem a outra paridade. As células são disjuntas e o peso é constante em cada uma. Consequentemente, $r_X=h^2a^2\max_X d/\pi^2$ controla toda a parte excepcional comprimida. Nos três blocos de maior massa da tabela V86, os intervalos começam em 5266,125, 6725,625 e 10677,4375. São 53 células e o maior valor de $d$ é $6098669/10^6$. Com $a<1{,}568$ e $\pi>3{,}14$, obtém-se $r_X<0{,}005940568$. A soma de operadores positivos dá teto $c_0=c_Y+r_X$ sem custo de fase entre os dois grupos. Um teto ordinário abaixo de $1{,}954059432$ deixaria reserva para a meta $1{,}96$. Essa condição depende de um recinto de $c_Y$ para a partição e os fatores ordinários escolhidos.

Para pagar a parte excepcional sem multiplicar sua diagonal por um fator de Young, aplique a desigualdade de dois termos diretamente ao bloco cruzado. Para $\eta>0$,

$$
D_X\preceq PD_XP+\eta^{-1}PD_XQD_XP+QD_XQ+\eta Q.
$$

Se $R_Y$ é a soma ordinária com seus fatores residuais e $Q(R_Y+D_X)Q\preceq c_0 Q$, a penalidade excepcional da cabeça passa a ser $PD_XP+\eta^{-1}PD_XQD_XP$, e o teto escalar total fica em $c_0+\eta$. Pode-se usar qualquer $\eta>0$ com $c_0+\eta\le49/25$. Para os vetores capturados pelo adjunto das médias, há também um controle do novo débito cruzado. Seja $V=B_X^*GA^{-1/2}$ quando o Gram é positivo definido. Como $QB_X^*G=0$,

$$
QD_XV=QB_X^*(I-GG^*)KG A^{-1/2}.
$$

O primeiro fator tem norma no máximo $\sqrt{r_X}$. O segundo também, pois o complemento de Schur de $K$ dá $F_{12}^* A^{-1}F_{12}\preceq D_{22}\preceq r_X I$. Assim $\|QD_XV\|\le r_X$ e, nessa subdireção da cabeça, a dedução adicional é no máximo $r_X^2/\eta$. A verificação para a cabeça completa inclui os termos entre os modos antigos e as direções adicionadas.

### Projeção por momentos

Pode-se reduzir o número de direções com o mesmo princípio. Em cada banda excepcional $J$, escolha o centro $b_J$ e faça $G$ gerar as funções $\sqrt d(t)(t-b_J)^j\mathbf1_J$ para $0\le j<r$. A projeção $GG^*$ então aproxima $B_X f$ pelo polinômio de Taylor de $Ff$ multiplicado por $\sqrt d$. Em frequência real, Cauchy–Schwarz fornece $|(Ff)^{(r)}(t)|\le[2a^{2r+1}/(\pi(2r+1))]^{1/2}\|f\|$. Portanto vale

$$
\|(I-GG^*)B_X\|^2\le
\frac{2a_+^{2r+1}}{\pi_-(2r+1)(r!)^2}
\sum_J\int_J d(t)|t-b_J|^{2r}dt.
$$

A integral se calcula racionalmente. Para uma célula $[l,u]$ com peso constante $d_j$, sua parcela é $d_j[(u-b_J)^{2r+1}-(l-b_J)^{2r+1}]/(2r+1)$. Nos três blocos acima, com $a_+=1{,}568$ e $\pi_-=3{,}14$, o limite é inferior a $0{,}001047802$ para $r=3$ e a $0{,}0000249094$ para $r=4$. São até nove ou doze direções por paridade. Com $r=3$, o teto ordinário já verificado dá $c_0<1{,}892108$. Pode-se tomar $\eta=1/20$ e obter $c_0+\eta<1{,}942108$, pagando na cabeça o débito excepcional separado. Dentro do espaço capturado, o acréscimo cruzado é inferior a $2{,}2\cdot10^{-5}$. Essa comparação controla o complemento mesmo sem os termos mistos de frequência da primeira prova. O Gram de uma base e a montagem dos débitos na cabeça ainda exigem recintos dirigidos.

## Obstrução da cabeça com a tabela superior original

Para o primeiro bloco excepcional, use seu peso superior da V86 em $I=[5266{,}125,5267{,}25]$. Sua massa é $m=73200147/16000000$. Ponha $v=F^*(d\mathbf1_I/\sqrt m)$ e $u=Q_{600}v/\|Q_{600}v\|$. A escolha $E_i^*1$ da V86 contém $u$ após juntar os modos antigos. A escolha de todas as médias contém o mesmo vetor. A desigualdade $\sin x/x\ge1-x^2/6$ e a cota sobre o núcleo refletido dão

$$
\|v\|^2\ge m\left(\frac{a}{\pi}-\frac{a^3\operatorname{Var}(t)}{3\pi}-\frac1{2\pi\inf I}\right).
$$

Aqui a variância no peso $d(t)dt/m$ é a variância racional dos centros mais $h^2/12$. A fórmula dá $\|v\|^2>2{,}1673869$. Os recintos dos 600 coeficientes removidos usam a rotina V85 de ponto médio e erro de segunda derivada, aplicada agora às 18 células da tabela V86. Deram $\|P_{600}v\|^2<0{,}027416$ em ambas as paridades. Portanto $\|Q_{600}v\|^2>2{,}139$. Como $Q_{600}v$ é a imagem adjunta da constante de frequência normalizada, Cauchy–Schwarz dá $\langle D_Iu,u\rangle\ge\|Q_{600}v\|^2$.

Para $l=\inf I$ e $0\le t\le T$, o módulo do núcleo de $Fv(t)$ é majorado por $\sqrt m[1/(l-t)+1/(l+t)]/\pi$. Logo

$$
\|Fv\|_{[0,T]}^2\le \frac m{\pi^2}\left[\frac1{l-T}-\frac1{l+T}+\frac1l\log\frac{l+T}{l-T}\right].
$$

O lado direito dá norma inferior a $0{,}028$. Como $v$ já pertence ao espaço aumentado, use primeiro a direção normalizada $v/\|v\|$. Sua norma Fourier baixa fica abaixo de $0{,}020$ e seu débito de déficit é maior que $2{,}1673869$. O polo é inferior a $2\cdot10^{-6}$. De fato, em $t\in I$ a transformação de $P_\sigma e^{x/2}$ tem módulo menor que $3/t$ pela primitiva do exponencial. Então $|\langle v/\|v\|,P_\sigma e^{x/2}\rangle|\le 3\sqrt m/(l\|v\|)<0{,}001$. O símbolo baixo satisfaz $|s|<21$. Mesmo colocando fator um no débito de cabeça desse bloco, o quociente do minorante é inferior a $2+21(0{,}020)^2+2\cdot10^{-6}-2{,}1673869<-0{,}1589$. Isso também exclui a cabeça com débito excepcional separado na tabela superior original, pois a correção cruzada adicional é positiva e entra com sinal negativo. [Recinto da direção](enriched.py)

Como verificação da direção explicitamente em $Q_{600}$, subtrair $P_{600}v$ e normalizar dá $\|Fu\|_{[0,T]}<0{,}133$. O polo em $u\in Q_{600}$ tem módulo inferior a $10^{-6}$ pelo resto de Taylor do exponencial. Na cabeça que multiplica a penalidade em $I$ por um fator $k$ uniforme, ou por um fator ponto a ponto pelo menos $k$, o quociente de $u$ é no máximo

$$
2+21(0{,}133)^2+10^{-6}-2{,}139\,k.
$$

Ele é menor que $-0{,}00519$ para $k\ge10/9$. Isso abrange a regra $k=2$ da V86 e $k=9/8$ nesse bloco. São obstruções do minorante suficiente com a tabela superior e o débito especificados. A forma de Weil inclui a estrutura espectral descartada pelo minorante. Uma tabela refinada nos blocos excepcionais ou a recuperação de parte da contribuição espectral positiva requerem nova verificação. [Recinto V85 da projeção](../NUMERIA_P93V85/prime23.py) · [Refinamento local V87](refine.py)

## Condições restantes para o fechamento

A projeção exterior final deve conter a localização aumentada e os primeiros 3.675 modos de Legendre por paridade. Seu complemento é menor que o complemento de Legendre V85, preservando as cotas superiores de concentração, polo e borda quando o novo débito está inteiramente contido na cabeça. Isso não fornece os novos coeficientes do Gram nem a positividade da cabeça. As entradas da quadratura de baixa frequência continuam a satisfazer a envoltória analítica para funções normalizadas de suporte em $[-a,a]$. É preciso encerrar os novos valores nos nós, as normalizações, os débitos excepcionais e os termos mistos. Se o peso superior da tabela ainda consumir a margem da cabeça, refinar as células excepcionais diminui a penalidade na ordem de Loewner para a mesma projeção. O cruzamento de 23 exige os recintos completos e o piso dirigido nas duas paridades.
