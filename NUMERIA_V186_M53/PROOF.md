# M53 · Recuperação de uma parte positiva das translações

## Enunciado

Para cada paridade $p=0,1$ e cada linha aprovada em trials dos arquivos sector-0.json e sector-1.json, o campo physical fornece um piso positivo para a forma física de S37 em $E_h\oplus Q_{600}$. Aqui $E_h$ contém os índices $0\le j<h$ e $Q_b$ os índices $j\ge b$, sempre com graus $n=2j+p$. A forma usa a janela $[-a,a]$ de semicomprimento racional width, com $e_n(x)=\sqrt{(2n+1)/(2a)}P_n(x/a)$ e domínio de forma logarítmico da M31. Os índices $h\le j<600$ estão excluídos. A proposição não requer RH nem identificação com S30.

## 1. Parte da cota global que pode ser recuperada

Usamos a montagem de [M45](https://github.com/jbarumby/scicalc/blob/ae1ce2aad2ec403c80652b2e4a2408272ac1f750/NUMERIA_V186_M45/PROOF.md) e [M31](https://github.com/jbarumby/scicalc/blob/bc5d9f910e9d4706a1c01ccd66f6e5ccff649d90/NUMERIA_V186_M31/PROOF.md), ambas disponíveis também nos pacotes aninhados. Escreva
$$
W=K^*\alpha K-A+P,\quad
\alpha(t)=\Re\psi(1/4+it/2)-\log\pi .
$$
Aqui $K$ é a isometria cosseno ou seno com fator $1/\sqrt{\pi}$, $P$ é o polo assinado e $A$ soma os dois sentidos das translações de comprimento $\log q$, de peso $\log r/\sqrt q$ para as 13 potências $q=r^k\le23$, com extensão por zero. Usamos a cota racional $c$ recalculada com 32.768 células da M45. Como $A$ é autoadjunto e $\|A\|\le c$, o operador $R=cI-A$ satisfaz $0\preceq R\preceq2cI$.

Conservamos no bloco de cauda $T$ a parcela $Q_J R Q_J$, com $J=600$. De fato, a M45 substitui $-A$ por $-cI$ apenas nesse bloco, independentemente do argumento pelo resolvente para a parte arquimediana. Com $F=6000$, $b$ correspondente a $J\le j<F$ e $t$ a $j\ge F$, a prova da quarta ordem dá
$$
T\succeq D\oplus fI + Q_J R Q_J,\qquad D\succeq dI,\quad f/2>d>0.
$$
$D$ é a matriz de banda de semilargura quatro da M45. Os escalares $d,f$ são os pisos daquela etapa para $J,F$. O polo da cauda já foi contabilizado. A correção usa a diferença exata entre o termo original e a cota global.

## 2. Trinta e seis vetores de teste

Ponha $w=1/1000$ e $x_q=|\log q-a|$ para $q=5,7,3,11,13,2$. Para cada $l=-3,\ldots,2$ tome $I=[x_q+lw,x_q+(l+1)w]$. As colunas de $B$ são
$$
g_I=\frac{\mathbf1_I+(-1)^p\mathbf1_{-I}}{\sqrt{2w}} .
$$
Os intervalos estão contidos na janela. Cada grupo positivo e sua reflexão têm comprimento $6w$. O código prova que os centros distintos distam mais de $6w$ e que a distância entre qualquer centro transladado pelos 26 saltos e qualquer centro original também excede $6w$. Contatos entre intervalos vizinhos do mesmo grupo têm medida zero. Assim $B^*B=I$ e $B^*AB=0$. Este último teste inclui as translações de todas as 13 potências.

Defina $Z=RB$. Para qualquer vetor $u$, a não negatividade de $\langle u-Bv,R(u-Bv)\rangle$ com $v=Z^*u/c$ dá
$$
R\succeq ZZ^*/c,\qquad Z^*Z=B^*R^2B\preceq 2cB^*RB=2c^2 I .
$$
Pode-se escolher os intervalos após inspecionar os dados. A prova depende apenas das verificações acima e da fatoração posterior. As indicadoras só são usadas no operador limitado $R$.

## 3. Cálculo de coeficientes e reserva para a cauda exterior

Para $I=[l,r]$, escreva $H_n(y)=\int_{\max(-1,\min(1,y))}^1 P_n(u)\,du$. A contribuição de uma translação de deslocamento $s$ e peso assinado $\lambda$ à coluna de $Z$ é, após emparelhar os sentidos por reflexão e somar sobre eles,
$$
\lambda\sqrt{\frac{a(2n+1)}{w}}
\left[H_n((l+s)/a)-H_n((r+s)/a)\right].
$$
Inclui-se $s=0$ com peso $c$ e os demais com peso negativo. A expressão aproveita a paridade do grau. Os testes independentes integram separadamente os dois intervalos nos graus 0 a 3. O recorte em $[-1,1]$ vale também quando o argumento coincide com uma borda.

Para $n>0$ calculamos $H_n=(P_{n-1}-P_{n+1})/(2n+1)$ no argumento recortado. Para $n=0$ usamos um menos esse argumento. Na recorrência de três termos os pontos médios são acompanhados pelos raios dos resíduos. A identidade de função geradora da M31, válida inclusive nos extremos, limita cada erro até o grau $N+1$ por $(N+2)^2$ vezes a soma dos raios, com $N=2(F-1)+p$. O raio adicionado ao numerador é o dobro desse limite.

Seja $Z_0$ a matriz calculada das linhas $0,\ldots,F-1$, $Z_b$ seu trecho entre $J$ e $F-1$, e $Z_t$ o resto infinito. Calculamos o Gram total $M=Z^*Z$ antes de qualquer projeção em Legendre. Denote por $D_i$ a soma das indicadoras dos intervalos $I_i+s$ recortados na janela, cada uma com o respectivo peso assinado, incluindo a identidade de peso $c$. Para a reflexão $S$, a coluna é $(D_i+(-1)^p SD_i)/\sqrt{2w}$, pois $R$ comuta com $S$. Logo
$$
M_{ij}=\frac{\langle D_i,D_j\rangle+(-1)^p\langle D_i,SD_j\rangle}{w}.
$$
Cada produto é uma soma de comprimentos de interseção multiplicados pelos dois pesos. Para extremos $u,v$ e $r,s$ o comprimento é $\max(0,\min(v,s)-\max(u,r))$. Esta fórmula permanece válida se o recorte tornar um dos intervalos vazio. Um teste calcula uma forma quadrática diretamente com as duas reflexões, usando distâncias absolutas entre extremos recortados.

Por Parseval, $Z_t^* Z_t=M-Z_0^* Z_0$. Uma Cholesky dirigida comprova
$$
Z_t^*Z_t\preceq LI,\qquad L=k c^2/64,
$$
para o inteiro positivo registrado em exterior_64ths. A busca binária só seleciona o valor a testar. O valor sentinela 129 é rejeitado e cada redução do extremo superior exige uma fatoração positiva. As linhas anteriores a $J$ entram somente no cálculo da norma restante. A cota $2c^2 I$ da seção anterior serve como controle e é substituída aqui pelo Gram calculado.

Para vetores $u,v$ nos dois blocos da cauda temos
$$
\frac1c\|Z_b^*u+Z_t^*v\|^2+\frac f2\|v\|^2
\ge\frac{\|Z_b^*u\|^2}{\tau},\qquad \tau=c+2L/f .
$$
Basta aplicar a desigualdade triangular a $Z_b^*u$ e Cauchy–Schwarz com pesos $c$ e $2L/f$, usando $\|Z_t^*v\|\le\sqrt L\|v\|$. Para $L=0$ segue diretamente. Resta
$$
T\succeq (D+Z_b Z_b^*/\tau)\oplus (f/2)I .
$$
O custo real desta escolha é dobrar a cota de inverso além do índice 5999.

## 4. Inversão e certificação

Seja $V$ a matriz das linhas assinadas do logaritmo menos translações entre $J$ e $F-1$ no cruzado. Calculamos o Gram de $[V,Z_b]$ com peso $D^{-1}$ por $LDL^*$ em banda. Com $X=Z_b^*D^{-1}V$, a fórmula de Woodbury fornece
$$
G_b=V^*D^{-1}V-X^*(\tau I+Z_b^*D^{-1}Z_b)^{-1}X.
$$
Verificamos os pivôs e a positividade do denominador de ordem 36 antes da resolução em bolas. A identidade resulta da multiplicação pelo operador atualizado. A inversão em ordem reversa é válida em sentido de formas pela caracterização variacional do inverso.

A cabeça usa até 80 modos, com grau máximo 159. Temos $159+40<1200$. A separação das potências inversas até ordem 20 é também testada no código. A montagem confere as 6.400 entradas aritméticas por paridade contra uma segunda recorrência. O Gram exterior $G_A$ é o Gram espacial total menos todas as linhas até $F-1$. $G_L$ é o majorante angular da S44 de posto de expansão 20 a partir do grau $12000+p$. Usamos os mesmos controles da M45 para o resto da digama $\epsilon$ e o polo cruzado $\rho$. Com $y=1/64$ e $\nu=2^{-32}$, duas aplicações de Young dão para o cruzado físico $C$
$$
C^*T^{-1} C\preceq G=(1+\nu)
\left[G_b+\frac{2}{f}\big((1+y)G_A+(1+1/y)G_L\big)\right]
+(1+1/\nu)\frac{(\epsilon+\rho)^2}{d} I .
$$
O termo de erro usa o piso global $d$. A parcela $R$ só foi usada na cauda. A cabeça $H$ e o cruzado conservam as translações originais e não recebem um segundo desconto.

Para cada prefixo aprovado a Cholesky em blocos de até 16 certifica $H-G\succeq\delta I$ na restrição, com $\delta$ diádico positivo. Como $\|T^{-1}C\|\le\sqrt{\|G\|_\infty/d}$, completar o quadrado no bloco de cauda dá o piso físico
$$
\frac{\min(\delta,d)}{(1+\sqrt{\|G\|_\infty/d})^2}.
$$
A norma aqui é a soma máxima de módulos por linha do majorante simétrico restrito ao prefixo. A prova cobre todas as direções nesse subespaço.

O controle sem a correção usa a mesma montagem de 80 modos e o piso exterior $f$. Para reproduzir especificamente a direção da M45 recalculamos seu majorante angular com 54 modos a 1024 bits. O código autentica os dois arquivos de referência e verifica, no par, a interseção dos três quocientes de Rayleigh com os intervalos arquivados. Os percentuais servem apenas ao diagnóstico.
