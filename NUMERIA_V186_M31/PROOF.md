# Forma de Weil em uma janela fixa e minorante tridiagonal

## Enunciado e dependências

Para cada paridade $p=0,1$ usamos o semicomprimento racional $a$ registrado no campo width, os graus $n=2j+p$ e
$e_n(x)=\sqrt{(2n+1)/(2a)}P_n(x/a)$ em $[-a,a]$.
Seja $E_h$ a síntese dos primeiros $h$ vetores da paridade e $Q_J$ a projeção sobre os índices $j\ge J=600$. Provamos os pisos das linhas pass de result-0.json e result-1.json para o Schur e a forma no subespaço $E_h\oplus Q_J$. Os índices $h,\ldots,599$ ficam de fora. O índice 3000 é um índice de Legendre por paridade, de grau $6000+p$.

Adotamos a forma física de S37, seções 1 a 3. A isometria $K$ é a transformada cosseno ou seno no semieixo com normalização $1/\sqrt{\pi}$. Usamos
$$
W=K^*\alpha K-A+P,\qquad \alpha(t)=\Re\psi(1/4+it/2)-\log\pi .
$$
O domínio de forma requer $\int\log(2+t)|Kf|^2dt<\infty$.
A soma $A$ contém as duas translações com extensão por zero e pesos $\log r/\sqrt q$ para $q=r^k\le23$. O polo é $P=2(-1)^p vv^*$ com $v$ a projeção de $e^{x/2}$. O código verifica a largura V97, a lista de 13 potências e a testemunha espacial com 4096 pesos pelo procedimento S44. Assim $A\preceq cI$ com $c$ racional autenticado. Denotamos o bloco de cabeça por $H$, o cruzado por $C$ e a compressão em $Q_J$ por $T$. A prova usa os blocos de $W$ diretamente e independe de RH e de qualquer identificação da matriz S30.

## Uma primitiva e a matriz de $t^{-2}$

Nesta seção $U=K|_{Q_J}$, $X$ multiplica por $t^{-2}$ e $B=U^*XU$ no sentido de formas. Todo elemento da cauda tem média zero. Sua primitiva de extremo esquerdo zero também se anula no extremo direito. A extensão por zero e Plancherel dão $\langle f,Bf\rangle=\|\int_{-a}^{x}f\|^2$. Em graus consecutivos da paridade,
$$
I e_n=u_n e_{n+1}-v_n e_{n-1},\quad
u_n=\frac a{\sqrt{(2n+1)(2n+3)}},\quad
v_n=\frac a{\sqrt{(2n+1)(2n-1)}} .
$$
A identidade segue de $(2n+1)P_n=P'_{n+1}-P'_{n-1}$. Vale primeiro para somas finitas e passa à cauda toda pela continuidade da primitiva em $L^2$.

Defina $D=\operatorname{diag}(b_n)$ com
$b_n=2(u_n^2+v_n^2)=4a^2/((2n-1)(2n+3))$.
A diferença $D-B$ é a soma das formas positivas
$|u_n f_n+v_{n+2}f_{n+2}|^2$ e do termo da borda esquerda $v_{2J+p}^2|f_{2J+p}|^2$. Isso fixa também o sinal positivo dos termos fora da diagonal de $D-B$.

## Cota logarítmica com ligações entre vizinhos

Para $s>0$, complete o quadrado na norma com peso $X+s$ usando como vetor de teste $U(D+s)^{-1}f$. Ele pertence ao domínio de $(X+s)^{1/2}$ pela identidade da primitiva. Resulta
$$
U^*(X+s)^{-1}U\succeq (D+s)^{-1}
 +(D+s)^{-1}(D-B)(D+s)^{-1}.
$$
Descartamos todas as parcelas positivas do último termo no controle diagonal. No ensaio tridiagonal conservamos as ligações inteiramente contidas em $[600,3000)$ ou $[3000,6000)$. Em particular, ao cortar uma ligação removemos a forma positiva inteira, incluindo as duas contribuições diagonais.

Subtraia $(1+s)^{-1}I$, divida por dois e integre em $s$ de zero ao infinito. A identidade escalar é
$\int_0^\infty[(x+s)^{-1}-(1+s)^{-1}]\,ds=-\log x$.
Para rigor no limite, integre primeiro em um intervalo compacto. No lado de $X$ o módulo da integral truncada é dominado por $|\log X|$, integrável na medida do vetor pelo domínio de forma em alta frequência e pela primitiva em baixa frequência. Para $D$ todos os $b_n<1$, logo vale convergência monótona e a desigualdade garante finitude no domínio em questão. As ligações retidas são finitas e positivas. Segue
$$
U^*\log(t)U\succeq-\tfrac12\log D + Z .
$$
Para uma ligação entre $n$ e $n+2$, escreva $x=b_n$, $y=b_{n+2}$, $u=u_n$, $v=v_{n+2}$. Sua contribuição a $Z$ é
$$
\frac12\begin{pmatrix}
u^2/x & uv\log(x/y)/(x-y)\\
uv\log(x/y)/(x-y) & v^2/y
\end{pmatrix}.
$$
Essas são as integrais de $(x+s)^{-2}$ e de $[(x+s)(y+s)]^{-1}$ com os fatores correspondentes.

Pela fórmula de Binet da S32, seção 3, $\alpha\ge \log(t/(2\pi))-2/t^2-1/(3t)$ para todo $t>0$. Usamos $B\preceq D$ e Cauchy–Schwarz para limitar $U^*t^{-1}U\preceq\sqrt{b_{2J+p}}I$. O polo par é positivo. No ímpar, subtrair o Taylor de grau $2J-1$ de $e^{x/2}$ limita a perda por $\pi_J=4ae^a(a/2)^{4J}/((2J)!)^2$. Com $\pi_J=0$ no par, obtemos
$$
T\succeq\operatorname{diag}(d_j)+Z,\quad
d_j=-\frac12\log b_n-\log(2\pi)-2b_n-\frac{\sqrt{b_{2J+p}}}{3}-c-\pi_J .
$$
Os $d_j$ crescem pois $b_n$ decresce. Substituímos os $d_j$ de $j\ge6000$ por $d_{6000}$. Arb verifica $d_{600}>0$ e os pivôs da fatoração tridiagonal. Assim podemos inverter a desigualdade em ordem reversa, inclusive para o operador de forma não limitado.

## Montagem e erros

A cabeça usa os momentos refletidos e a convolução de contato da prova S44. A integral das translações é conferida com outra recorrência em cada uma das 2304 posições por paridade. Para as linhas de $A E_h$ usamos a integração de $P_n(x)P_m(x-y)$ em $[y-1,1]$, onde $y=\log q/a$. A reflexão faz os dois sentidos iguais e cancela o fator $1/2$ da normalização. A recorrência de $xP_n$ produz todos os momentos a partir das primitivas de $P_n$. O Gram total vem de Gauss–Legendre exata em cada intervalo de contato, com a ordem e o grau especificados em quad.

Para certificar a recorrência longa, sejam $w_n$ os pontos médios computados, $x=y-1$, $w_0=1$, $r_1=w_1-x$ e
$r_{n+1}=w_{n+1}-((2n+1)xw_n-nw_{n-1})/(n+1)$.
Cada $|r_k|$ é limitado pelo raio da operação com os pontos anteriores e o intervalo de $x$. Para o erro $E(z)=\sum(w_n-P_n(x))z^n$ e $F(z)=(1-2xz+z^2)^{-1/2}$, a recorrência fornece formalmente
$$
E(z)=F(z)\int_0^z F(t)\sum_{k\ge1} k r_k t^{k-1}dt .
$$
Como $|P_i(x)|\le1$, a contribuição de $r_k$ ao coeficiente $n$ é limitada por $|r_k|\sum_{i=0}^{n-k} k/(k+i)\le n|r_k|$. O código usa a reserva maior $(\mathrm{last}+2)^2\sum|r_k|$ até $\mathrm{last}+1$. Não há pressuposto de estabilidade em ponto flutuante.

Nas linhas $600\le j<6000$ a parte principal do cruzado é
$$
V_{jm}=\frac{\sqrt{(2n+1)(2m+1)}}{(n-m)(n+m+1)}-(A E_h)_{jm}.
$$
A primeira parcela é a identidade logarítmica de S37, seção 3. A expansão da digama de S41, com ordem 20 e transição em 500 conforme moved_cut.py da S44, tem cruzados de potências inversas exatamente nulos pois $95+40<1200$. O resto tem norma limitada por $\epsilon$ pela estimativa de Poisson em $(0,1)$, pelo envelope evanescente em $[1,500]$ e pelo resto uniforme acima de 500. O polo cruzado tem norma limitada por $\rho=4ae^a(a/2)^{2J}/(2J)!$. Os valores dirigidos constam nos JSON.

Sejam $D_1,D_2$ os dois blocos tridiagonais do minorante e $V_i$ as respectivas linhas. O código calcula $V_i^*D_i^{-1}V_i$ por eliminação LDL e substituição direta com Arb. Por Parseval, $G_A$ é o Gram espacial total menos o Gram das linhas $0,\ldots,5999$. Para o Gram logarítmico restante usamos o majorante angular $G_L$ de S41 com 20 termos, momentos de Hurwitz da S44 e todos os cruzados de Hankel. O limite inferior de grau é $12000+p$. As provas correspondentes estão nos arquivos S41/PROOF.md e S44/PROOF.md dos pacotes de entrada.

Com $\nu=1/256$, $y=1/64$, duas aplicações de Young dão
$$
C^*T^{-1}C\preceq G=(1+\nu)\left[
\sum_{i=1}^2 V_i^*D_i^{-1}V_i+
\frac{(1+y)G_A+(1+1/y)G_L}{d_{6000}}\right]
+(1+1/\nu)\frac{(\epsilon+\rho)^2}{d_{600}}I.
$$
A translação 23 integra $A$ uma vez em cada bloco físico. O cap espacial pertence a $T$, o Gram pertence ao cruzado e a cabeça usa a translação assinada. Não se adicionam os débitos históricos V87 ou S30. Os termos de polo de cabeça, cruzado e cauda correspondem a blocos distintos.

A Cholesky dirigida por blocos de até 16 verifica $H-G-\delta I\succ0$. O piso no espaço físico é
$\min(\delta,d_{600})/(1+\sqrt{\|G\|_\infty/d_{600}})^2$
pela congruência triangular do Schur e $T^{-2}\preceq T^{-1}/d_{600}$. A norma de soma de linhas limita a norma espectral da matriz simétrica. Uma direção negativa de $H-G$ só refuta esse minorante.

## Experimento aritmético separado

Se $U_A$ contém as linhas de translação de 3000 até 5999, comparamos
$G_0=(U_A^*U_A+G_A)/d_{3000}$ e
$G_1=U_A^*D_2^{-1}U_A+G_A/d_{6000}$.
A referência usa o mesmo primeiro bloco e aplica Young já em 3000. Para uma direção local, fixamos a última coordenada em 1 e resolvemos nas anteriores o sistema central do Schur de referência. Os pontos médios são diádicos e os quocientes são reavaliados com intervalos. Os fatores comuns de Young se cancelam para a razão aritmética. O teste uniforme de $k$ pontos-base verifica por Cholesky $(10000-k)G_0-10000G_1\succ0$ no prefixo de 31. Nenhum percentual entra na construção de $G$.

O manifesto externo até E30 não inclui os bytes de quadratic_winner.py nem o vetor original. A referência local já passa em 31 modos. Não se atribui a ela o déficit informado nem se infere a redução na direção original.
