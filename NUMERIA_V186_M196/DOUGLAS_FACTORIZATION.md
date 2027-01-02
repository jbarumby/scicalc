# Controle do resolvente por fatoração e por formas

## 1. Formulação que inclui o caso não limitado

Sejam $X,Y$ espaços de Hilbert complexos, $J_0:Y\to X$ limitado
e $M$ autoadjunto não negativo em $X$, com domínio denso. Denote
$T=M^{1/2}$, $X_0=(\ker T)^\perp$ e $m[x]=\|Tx\|^2$ em
$\mathcal V=\operatorname{Dom}T$. Para $c\ge0$ finito, as condições
seguintes são equivalentes.

1. Para todo $y\in Y$,
   $\sup_{x\in\mathcal V}(2\Re\langle J_0y,x\rangle-m[x])\le c\|y\|^2$.
2. $J_0J_0^*\preceq c M$ como formas, isto é,
   $\|J_0^*x\|^2\le c\|Tx\|^2$ em $\mathcal V$.
3. Existe $B:Y\to X$ limitado, $\|B\|^2\le c$, com
   $B(Y)\subset\mathcal V$ e $J_0=TB$.
4. $J_0Y\perp\ker M$ e, para a medida espectral $E$ de $M$,
   $$
    \int_{(0,\infty)}\frac{d\|E(t)J_0y\|^2}{t}\le c\|y\|^2
    \qquad(y\in Y).
   $$

Na última fórmula a medida escalar é $I\mapsto\|E(I)J_0y\|^2$.
Para provar a primeira equivalência otimize a fase e o módulo de
um múltiplo escalar de $x$. O supremo é infinito se $Tx=0$ e o
funcional não se anula ali. Nos outros casos finitos a condição é
$|\langle J_0y,x\rangle|\le\sqrt c\,\|Tx\|\|y\|$. Tome o supremo em
$y$ unitário para obter 2.

Sob 2, a aplicação $Tx\mapsto J_0^*x$ está bem definida na imagem
de $T$ e tem norma no máximo $\sqrt c$. Estenda-a por continuidade
a $X_0=\overline{\operatorname{ran}T}$ e por zero a $\ker T$,
obtendo $D:X\to Y$. O adjunto $B=D^*$ satisfaz
$\langle Tx,By\rangle=\langle x,J_0 y\rangle$ para todo $x\in\mathcal V$.
Pela definição de adjunto, $By\in\operatorname{Dom}T^*=\mathcal V$
e $TBy=J_0y$. Inversamente, 3 dá 2 por Cauchy–Schwarz.
Esta é a construção da solução reduzida de Douglas, com a condição
de domínio provada explicitamente. Aplicar o lema de operadores
limitados diretamente a uma raiz não limitada omitiria essa etapa.
A aplicação $B$ também é limitada para a norma de gráfico de $T$,
pois $\|TBy\|\le\|J_0\|\|y\|$.

A solução com imagem em $X_0$ é única e é a de menor norma ponto a
ponto. O cálculo funcional dá $B=M^{-1/2}J_0$ em $X_0$ e prova
a equivalência com 4. A inclusão na **imagem** de $T$ por si só,
para todo $y$, bastaria para a existência de algum $c$ pela fechadura
da solução reduzida e o teorema do gráfico fechado. Inclusão apenas
no fecho da imagem não basta. Por exemplo, em $\ell^2$, $M_{jj}=j^{-2}$
e $J_0(1)_j=1/j$ têm imagem densa para $T$, mas a integral de 4 diverge.

Completar o quadrado no espaço $X_0$ dá
$$
 2\Re\langle J_0y,x\rangle-m[x]=\|By\|^2-\|Tx-By\|^2.
$$
O supremo é $\|By\|^2$ pela densidade, mesmo quando não há máximo.
Trocar $\mathcal V$ por $\operatorname{Dom}M$ conserva o supremo
pela aproximação espectral truncada. Há máximo se e somente se
$J_0 y\in\operatorname{ran}M$, equivalendo a $By\in\operatorname{ran}T$
para a solução reduzida. Se $M\succeq\ell I$ com $\ell>0$, o máximo
é atingido unicamente em $M^{-1}J_0y$. Nesse caso
$$
 R=J_0^*M^{-1}J_0=B^*B,\qquad
 \|R\|=\|B\|^2=\inf\{c:J_0J_0^*\preceq cM\}.
$$
No caso geral finito, $B^*B$ define o sanduíche **como forma**
sem exigir que $M^{-1}J_0$ seja aplicável em todo $Y$.
O descarte do núcleo sem verificar ortogonalidade invalidaria a prova.

## 2. Redução de M195, inversa ponderada e levantamento

Considere uma forma fechada $A$ com piso positivo e uma aplicação
limitada $C:Y\to H$. Tome $U:X\to H$ isométrica de posto finito
com imagem no domínio de forma, $Q=I-UU^*$ e $F=U-Z$ com $QZ=Z$
e colunas de $F$ no domínio do **operador** $A$. A decomposição
$f=Fx+z$, $x=U^*f$, $Qz=z$, é única. Seja $A_Q$ a realização da
forma restrita em $QH$. Seu domínio de forma é denso nesse espaço
por projeção de vetores do domínio original. Suponha
$A_Q\succeq B_Q\succeq d I$, $d>0$, com inclusão dos domínios de
forma correspondente. Defina
$$
 D=QAF,\quad M=F^*AF-D^*B_Q^{-1}D,\qquad
 J_0=F^*C-D^*B_Q^{-1}QC.
$$
Em $2\Re\langle Cy,f\rangle-A[f]$, o supremo em $z$ é majorado
acrescentando $\|B_Q^{-1/2}(QCy-Dx)\|^2$ à parte em $x$.
Isso fixa **simultaneamente** os sinais em $M,J_0$ e o débito direto.
Se $M\succ0$, segue
$$
 C^*A^{-1}C\preceq C^*QB_Q^{-1}QC+J_0^*M^{-1}J_0. \tag{1}
$$
Se $B_Q=A_Q$, há igualdade e $M$ é positivo pela minimização do
piso de $A$ em $z$. Um minorante ruim de cauda pode perder essa
positividade. A sua inversa não pode então ser usada sem justificação.

Para $M\succ0$, uma mudança invertível de coordenadas $x=S z$
substitui $(M,J_0)$ por $(S^*MS,S^*J_0)$ sem alterar $R$.
O quociente generalizado de $(J_0J_0^*,M)$ é a normalização correta
mesmo quando a base física é oblíqua. No caso não limitado exigimos
que a mudança transporte bijetivamente os domínios de forma.
Para uma matriz positiva, qualquer pré-condicionador invertível
$P$ com $\|I-P^*MP\|\le\eta<1$ dá a inclusão
$$
 \frac{J_0^*PP^*J_0}{1+\eta}\preceq R
 \preceq\frac{J_0^*PP^*J_0}{1-\eta}.
$$
A congruência atua **também** sobre o cruzado.
A [compressão harmônica](HARMONIC.md) e a
[ponte histórica](S30_BRIDGE.md) ilustram a importância da métrica.

## 3. Resíduos e canais de baixa energia

Com $M\succeq\ell I$ e $X$ uma proposta limitada para $M^{-1}J_0$
com imagem em $\operatorname{Dom}M$ e $MX$ limitado, ponha
$D_0=J_0-MX$. Expansão exata dá
$$
 R=J_0^*X+X^*J_0-X^*MX+D_0^*M^{-1}D_0 .
$$
Esta é a identidade residual usada em M192R1. Para uma partição
espectral $I_j$ com $0<b_j\le\inf I_j$,
o último custo é majorado por
$\sum_j b_j^{-1}D_0^*E(I_j)D_0$ em formas. Se $D_0$ se anula em
$E((0,t))$, apenas $1/t$ é necessário. Outra escolha é substituir
$M^{-1}$ por $H^{-1}$ com $0<dI\preceq H\preceq M$.
A ordem segue por tomar supremos na fórmula variacional.
Na atualização $H=H_0+VV^*$ de posto finito usa-se uma só correção
$$
 H^{-1}=H_0^{-1}-H_0^{-1}V(I+V^*H_0^{-1}V)^{-1}V^*H_0^{-1}
$$
por multiplicação, com $H_0$ de piso positivo. A correção já
incluída em uma forma reduzida não pode ser creditada novamente.

Se $E$ é a medida espectral de $M$, a resposta relevante é a
integral **matricial** $\int t^{-1}J_0^* E(dt)J_0$, em cada vetor
de entrada fixado. Só importa a parte cíclica gerada pelos $E(I)J_0y$.
Um controle localizado suficiente, em bandas
$I_j=(2^{-j-1},2^{-j}]$, $j\ge0$, é
$\sum_j 2^{j+1}J_0^*E(I_j)J_0\preceq cI$. Ele é necessário a menos
de um fator 2 no custo de baixa energia. A parte acima de 1 custa
no máximo $J_0^*E((1,\infty))J_0$. Por exemplo, em dimensão $n$,
$M=\operatorname{diag}(2^{-j})_{j=1}^n$ e $J_0=M^{1/2}$ dão
$R=I$ enquanto a soma das normas das $n$ contribuições é $n$.
Em contraste, para uma só coluna com entradas $2^{-j/2}$ o custo
é $n$. A orientação não pode ser recuperada das normas de banda.

Em [WEIGHTED_RESOLVENT](WEIGHTED_RESOLVENT.md) construímos uma proposta
$X$ para a transferência física com resíduo regularizado, estimamos a
parte direta e isolamos um único teste ponderado em dimensão finita.
A [extensão](UNIFORM_EXTENSION.md) explica qual controle da solução
reduzida de Douglas ainda falta para alcançar todas as larguras.
