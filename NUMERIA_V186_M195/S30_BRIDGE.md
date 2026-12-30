# S30–S37 na semilargura histórica

## Resultado e alcance

Há três afirmações de naturezas diferentes.

1. O Schur **físico**, eliminada toda a cauda e a cabeça localizada, domina
   $2^{-30}G$ nas coordenadas da extensão. Isto decorre da
   [prova física M193](../NUMERIA_V186_M193/BRIDGE.md).
2. Sob a cobertura espectral e o teto localizado de S32, construímos aqui um
   minorante explícito $T$ com um quadrado positivo adicional. Pode-se
   recuperar o coeficiente $1023/16384$ em pelo menos 334 dimensões da
   extensão de 400, pagando um resto em norma física menor que $2^{-436}$.
3. Para identificar o resultado com **K400** são necessárias ainda as
   hipóteses da seção 6. Sob elas, a redução com cauda a partir de 3600
   domina K400 com folga superior a $10^{-8}I$ em coordenadas, nas duas
   paridades. Essa redução deixa de fora 2600 dimensões por paridade.

O programa [bridge195.py](bridge195.py) calcula as constantes e confronta
os recibos. As matrizes densas históricas e a aritmética nodal do traço
permanecem por reconstruir. Mantêm-se falsas as marcas da ponte, da cabeça
histórica completa de 1050, de L2, L3 e RH. Toda esta página usa o
**mesmo racional** $a$ de S37, registrado em `half_width` pela auditoria.
A mudança de largura altera funções, suportes e matrizes.

## 1. Espaços, base e normalização

Fixada a paridade $p$, em $H=L^2([-a,a])_p$ usamos o produto antilinear
no primeiro argumento. Seja $k_t(x)$ igual a $\cos(tx)/\sqrt\pi$ no par
e $\sin(tx)/\sqrt\pi$ no ímpar. A extensão por zero e Plancherel dão
$\|Kf\|_{L^2(0,\infty)}=\|f\|$ para $Kf(t)=\langle k_t,f\rangle$.
O modo $m=2j+p$ da síntese ortonormal $E_N$, $0\le j<N$, é
$\sqrt{(2m+1)/(2a)}P_m(x/a)$. A integral de Rodrigues contra a onda
plana dá sua avaliação $(-1)^j\sqrt{2a(2m+1)/\pi}\,j_m(at)$ com
$j_m$ de Bessel esférica. Escrevemos $Q_N=I-E_NE_N^*$.

Usamos a [definição da forma física](../NUMERIA_V186_M193/AUDIT.md)
no domínio $\mathcal D=\{f\in H:\sqrt{\log(2+t)}Kf\in L^2\}$. Por
Fourier, as duas translações comprimidas de cada potência $q=r^j$,
$r$ primo, produzem o multiplicador $2\cos(t\log q)$. Assim

$$
\begin{aligned}
\alpha(t)&=\Re\psi(1/4+it/2)-\log\pi,\\
s(t)&=\alpha(t)-2-\sum_{q=r^j\le19}2(\log r)q^{-1/2}\cos(t\log q),\\
W&=2I+K^*sK-\mathcal A_{23}+2(-1)^p vv^*,
\qquad v=\operatorname{proj}_H e^{x/2}.
\end{aligned}
$$

Aqui $\mathcal A_{23}$ soma as translações de $\pm\log23$ com peso
$\kappa=\log23/\sqrt{23}$. Há doze potências regulares e
$0<\Delta=2a-\log23<5{,}01\cdot10^{-77}$, com $2a<\log25$.

Seja $X$ a síntese dos doze momentos de
[M193, §2](../NUMERIA_V186_M193/BRIDGE.md). Em cada intervalo $I_b$
de centro $b$ e extremos $(84258,84276)/16$, $(107610,107628)/16$ ou
$(170839,170856)/16$ tomam-se os vetores
$\int_{I_b} d_X(t)(t-b)^j k_t\,dt$, $0\le j<4$, com a densidade refinada
V87. São independentes módulo qualquer $E_N$. De fato uma combinação
polinomial na janela se prolongaria a esse polinômio em toda a reta por
analiticidade. Por Riemann–Lebesgue tenderia a zero, logo seria nula.
Pela injetividade de Fourier após reflexão, o polinômio em frequência
se anularia em cada suporte de massa positiva, anulando os coeficientes.

Com fatores de Cholesky inferiores $L_NL_N^*=X^*Q_NX$, escreva

$$
U_N=Q_NXL_N^{-*},\quad U=U_{600},\quad
A_0=[E_{600},U],\quad P=A_0A_0^*,\quad Q=I-P .
$$

Se $F_N$ sintetiza os modos $600\le j<N$,
$J=F_N^*U$ e $V_N=QF_N$, então

$$
U=F_NJ+U_N(L_{600}^{-1}L_N)^*,\quad
V_N^* k_t=F_N^* k_t-JU^*k_t,\quad G_N=V_N^*V_N=I-JJ^* .
$$

A primeira identidade vem de $Q_{600}=F_NF_N^*+Q_N$.
Para $R$ invertível de ordem 612, $S_N=[A_0R,V_N]$ tem Gram
$\operatorname{diag}(R^*R,G_N)$ e imagem
$\mathcal H_N=E_N+\operatorname{ran}U$ de dimensão $N+12$.
Seu complemento é $Y_N=Q_NH\cap U^\perp\subset QH$.
A [reconstrução M193](../NUMERIA_V186_M193/BRIDGE.md) certificou
$G_{1000}\succeq(41/50)I$ e $G_{1050}\succeq(79/100)I$.
A ampliação de 1012 para 1062 coordenadas exige 50 novas e todos
os cruzados. Usar $Q_NH$ inteiro no teto localizado trocaria o espaço.

Fixe $A=A_0R$, $V=V_{1000}$ e $G=G_{1000}$. Defina

$$
\mathcal S_M[y]=\inf_{x\in\mathbb C^{612},\,z\in Y_M\cap\mathcal D}
 W[Ax+Vy+z],\qquad M\ge1000 .
$$

A forma é fechada. As colunas finitas são suaves na janela e suas
transformadas decaem como $O(1/t)$, logo pertencem até ao domínio do
operador. Retirar projeções finitas preserva o domínio e dá restrições
densas e fechadas nos complementos. A coercividade garante o mínimo
por solução da equação variacional. Por M193,

$$
W\succeq\delta_p E_{193}E_{193}^*+2^{-30}Q_{193},
\quad(\delta_0,\delta_1)=(2^{-376},2^{-364}).
$$

Como $Vy\perp Ax,z,E_{193}$, segue $\mathcal S_{1000}\succeq2^{-30}G$.
Vale a mesma dedução trocando 1000 por 1050 em todos os espaços.
Trata-se de controle físico inclusive dos cruzados.

## 2. Símbolo, borda e polo

O código verifica a soma crescente em $t\ge0$ de
$g(j+1/4)$ para $\alpha(t)-\alpha(0)$, com
$g(x)=(t/2)^2/[x(x^2+(t/2)^2)]$. Pelo decréscimo em $x$, a cauda
desde $j=1024$ está entre $\log(1+(t/(2u))^2)/2$ e esse valor mais
$g(u)$ para $u=1024+1/4$. Limitando os cossenos por um em módulo resulta

$$
|s|<21\quad(0\le t\le4500),\qquad
s>0{,}005\quad(t\ge21\,000\,000),\qquad
s>\kappa(1+1/\theta)+0{,}09\quad(t\ge\Omega)
$$

com $\theta=8/15$, $\Omega=150\,000\,000$.

Na reta, decomponha a extensão de $f$ em frequências de módulo até
$\Omega$ e as restantes, $f_<+f_>$. Pela paridade e pela desigualdade
do produto, $\mathcal A_{23}[f]\le2\kappa\int_{a-\Delta}^a |f|^2$.
Use Young com pesos $1+\theta,1+1/\theta$. As duas franjas simétricas
são disjuntas, logo a parte alta custa no máximo
$\kappa(1+1/\theta)\|f_>\|^2$, absorvida acima de $\Omega$.
Para a parte baixa, $f_<(a)=\langle e_a,f\rangle$, onde
$e_a$ é a projeção em $H$ de $\sin(\Omega(a-x))/(\pi(a-x))$.
Por Plancherel e Cauchy–Schwarz,
$\|e_a\|^2\le\Omega/\pi<48\,000\,000$ e
$\|f_<'\|_\infty\le\sqrt{\Omega^3/(3\pi)}\|f\|$.
Separar o valor no extremo e o incremento com pesos dois e integrar
o quadrado da distância dá custo máximo
$\gamma|\langle e_a,f\rangle|^2+\epsilon\|f\|^2$ com

$$
\gamma=4\kappa(1+\theta)\Delta<2{,}005\cdot10^{-76},
\qquad \epsilon=\gamma\Delta^2\Omega^3/(9\pi)<6\cdot10^{-206}.
$$

Permitimos $\gamma\le\gamma'\le2{,}006\cdot10^{-76}$.
O polo é projetado em $v_0=E_{600}E_{600}^*v$.
Por Taylor de grau 1199 seguido da projeção de paridade,
$\|Q_{600}v\|\le\sqrt{2a}\,e^{a/2}(a/2)^{1200}/1200!$.
A diferença dos termos polares tem norma no máximo
$4\sqrt{2\sinh a}\|Q_{600}v\|<2^{-9000}$. Este débito cobre também
o cruzado polar.

## 3. Quadraturas em norma de operador

Escreva $\mathcal G_n(w)=\sum_\lambda \omega_\lambda w(t_\lambda)
k_{t_\lambda}k_{t_\lambda}^*$ para os pesos positivos de Gauss–Legendre
em cada painel da malha indicada. A malha GL144 de S27C usa quartos
até 16, comprimentos até 16 depois, com cortes nas sete bandas de
extremos $0,500,1000,2000,3000,4000,4250,4500$. Recalculamos o hash de
349 painéis e os recintos canônicos dos nós e pesos a escala $2^{768}$.
A mudança de sinal isola as raízes com a simetria e o grau. Para
$2/[(1-x^2)P'_{144}(x)^2]$ propagamos o raio $2^{-769}$ pelo limite
de $|P''_{144}|$ obtido da soma dos módulos dos coeficientes da
segunda derivada em $[-1,1]$. Os 288 momentos são testados em Arb.
A exatidão até grau 287 decorre da ortogonalidade de Legendre.

Para $|Kf|^2$ na reta use a extensão holomorfa por produto com a
reflexão conjugada, de módulo $\le (2a/\pi)e^{2ay}$ para $\|f\|=1$,
$y=|\Im t|$. Estenda a parte real da digama pela semissoma nos argumentos
$1/4\pm it/2$. Na elipse de Bernstein de parâmetro 4 sobre painel de
comprimento $l$, a altura é $15l/16$ e a extensão lateral $9l/16$.
Até 16, a parte real dos argumentos é ao menos $1/4-15/128$.
Depois, $\Re t\ge7$ e oito recorrências custam no máximo $16/7$,
levando a parte real a pelo menos $3/4$. Para $\Re z\ge L>0$,
$|z|\le U$, $UL>1$, Binet dá

$$
|\psi(z)|\le\log U+\pi/2+1/(2L)+1/(12L^2)
$$

por $|z^2+u^2|\ge L^2$ e $\int_0^\infty u/(e^{2\pi u}-1)\,du=1/24$.
O código usa $U=1/4+\text{deslocamento}+(T+8+2y_{\max})/2$
com $T=16,4500$ e limita os cossenos por $\cosh(y_{\max}\log19)$.
Os envelopes do produto com $s$, e também sem $s$, são 100 e $10^{41}$.
O resto da série de Chebyshev após grau 287 é no máximo
$2M4^{-288}/(1-1/4)$ para envelope $M$. Integral e quadratura têm
normas $l$, de modo que o erro total é no máximo
$16(16\cdot100+4484\cdot10^{41})/(3\cdot4^{288})<10^{-128}$.
O limite vale também em qualquer união de painéis.

Para as 36990 células ordinárias de largura $1/16$, o programa
reagrupa a tabela V86 usando lacunas maiores que 32 unidades, exclui os
três blocos excepcionais e soma as massas com fatores de Young $k_i$.
Obtém $M=73845799753/16000000$. Em GL24 use o resto da interpolação
de Hermite nos nós duplos. A integral do quadrado do Legendre mônico
no intervalo unitário é $1/[49\binom{48}{24}^2]$. Como
$\|\partial_t^j k_t\|\le\sqrt{2a/\pi}\,a^j/\sqrt{2j+1}$, Leibniz na
derivada 48 de $|Kf|^2$ dá, com $a_* =1{,}568$,

$$
d_{24}\le M\frac{2a_*}{3{,}14}
\frac{(2a_*/16)^{48}}{48!\,49\binom{48}{24}^2}
\;2^{-48}\sum_{j=0}^{48}
\frac{\binom{48}j}{\sqrt{(2j+1)(97-2j)}}<1{,}7\cdot10^{-122}.
$$

O escalar $\ell=2\cdot10^{-122}$ em norma física cobre GL24,
GL144, a projeção polar e $\epsilon$ uma única vez.

## 4. Minorante localizado e recuperação de um quadrado

A partir daqui usamos como **premissa espectral** a
[cobertura V86 e o teto S32](../NUMERIA_V186S37/replay/AUDIT_REPLAY_FULL/AUDIT_CHAIN.md).
Em $[4500,21\,000\,000]$ as densidades ordinárias e excepcionais
dominam $(-s)_+$. Com $D_i=K^*\mathbf1_{I_i}dK$,
$D_X=K^*\mathbf1_{\cup I_b}d_XK$, $\eta=1/16$,

$$
Q\left[\sum_i\frac{k_i}{k_i-1}D_i+D_X\right]Q+\eta Q
\preceq c_p Q\preceq c_* Q,\qquad c_*<49/25 .
$$

A soma racional dos tetos ordinário, excepcional e de $\eta$ é conferida
por paridade contra o teto comum $c_*$ de V87. A auditoria de M195 não
enumera as 13 880 957 folhas omitidas na cobertura V86.

Para $u=Pf$ e $w=Qf$, Young dá
$D_i[f]\le k_iD_i[u]+k_iD_i[w]/(k_i-1)$.
A identidade exata para o outro cruzado é

$$
D_X[f]=D_X[u]+16\|QD_Xu\|^2+D_X[w]+\eta\|w\|^2
 -\|4QD_Xu-w/4\|^2 .
$$

Escolha $\beta\in[0,1]$ constante em cada banda e subtraia a forma
positiva **discreta** $\mathcal G_{144}(\beta)$. Juntando as estimativas
anteriores, obtemos o operador limitado autoadjunto

$$
\begin{aligned}
T={}&(2-\ell)I+\mathcal G_{144}(s-\beta)
 +2(-1)^p v_0v_0^*-\gamma'e_ae_a^*\\
 &-P\left[\mathcal G_{24}\left(\sum_i k_i\mathbf1_{I_i}d\right)
 + D_X+16D_X Q D_X\right]P-c_*Q,\\
W[f]\ &\ge T[f]+\|4QD_XPf-Qf/4\|^2,\qquad f\in\mathcal D.
\end{aligned}
$$

Em $QH$ puro recupera-se $\eta$ exatamente. Para uma estimativa acoplada
seja $B$ a restrição de $K$ aos três blocos com medida $d_X(t)\,dt$ e
$\Pi$ a projeção nos polinômios de grau abaixo de 26 em cada bloco.
Então $D_X=B^*\Pi B+E$, $E=B^*(I-\Pi)B$. A massa total é menor que
12. Na elipse de parâmetro $r=59$, a semilargura de cada bloco é no
máximo $9/16$, logo a altura é no máximo $9(r-r^{-1})/32$.
O resto de Chebyshev de $Kf$ e a propriedade de melhor aproximação dão

$$
\|E\|\le\epsilon_X=12\frac{2a_*}{\pi}
\left(\frac{2e^{9a_*(r-r^{-1})/32}r^{-26}}{1-r^{-1}}\right)^2
 <1{,}61\cdot10^{-68}.
$$

A imagem $\mathcal M=\operatorname{ran}(QB^*\Pi)$ tem dimensão no
máximo $3(26-4)=66$, pois $Q$ anula os quatro momentos de cada bloco.
Seja $\Pi_L$ a projeção em
$L=\operatorname{ran}V_N\cap\mathcal M^\perp$. Projetar o quadrado acima
e usar $\|v'-u'\|^2\ge(1-1/1024)\|v'\|^2-1023\|u'\|^2$ dá

$$
W[f]\ge T[f]+\rho\|\Pi_L f\|^2-d_0\|Pf\|^2,\qquad
\rho=1023/16384,\qquad d_0=16\cdot1023\,\epsilon_X^2 .
$$

O cálculo dá $2^{376}d_0<2^{-60}$ e $10^{114}d_0<5\cdot10^{-18}$.
Assim $(1+2^{-60})W\succeq T+\rho\Pi_L$ pela coercividade física.
Para $N=1000,1050$ a dimensão de $L$ é ao menos 334, 384 respectivamente.
O ganho usa o mesmo quadrado que $\eta$ em $QH$ puro. Somá-los como
créditos independentes seria inválido. A estimativa funciona sem
calcular uma base de $L$.

## 5. Bandas, omissões e cauda remota

Para $r>1$, $b=r-1/r$, aproximar $k_t$ na variável $x/a$ até grau
$2N-1$ na elipse de parâmetro $r$, seguido da projeção de paridade, dá

$$
\|Q_Nk_t\|\le\sqrt{2a/\pi}\,\frac{2e^{atb/2}r^{-2N}}{1-r^{-1}},
\qquad
\int_0^Y\|Q_Nk_t\|^2\,dt\le
g(N,Y,r)=\frac{8e^{aYb}r^{-4N}}{\pi b(1-r^{-1})^2}.
$$

O mesmo limite vale para a soma GL144 positiva nos painéis até $Y$.
Com efeito, a quadratura da majorante exponencial é inferior à sua
integral pelo sinal do resto de Hermite de ordem 288.

Nos sete extremos direitos $Y_j$ de banda, os raios
$18,9,9/2,11/4,7/4,8/5,4/3$ dão $g(3675,Y_j,r_j)$ estritamente abaixo
dos sete $g_j$ racionais registrados com os $\beta_j$ de S27C.
O código verifica a identidade $\beta_j w_j\mu=441g_j$ para
$w_1=\cdots=w_6=1/1024$, $w_7=127/128$, e um único

$$
0{,}046<\mu<2-c_*-\ell-22g(3675,4500,4/3)-b_e,\qquad
b_e=2{,}006\cdot10^{-76}\cdot48\,000\,000 .
$$

A escolha $\gamma'=\gamma+\gamma^2\cdot48\,000\,000\cdot1024/\mu$
está no intervalo da seção 2. Estas verificações de compatibilidade
não eliminam a cauda em 1000. Na estimativa a seguir **mantemos** a
subtração de $\beta$ como perda e calculamos um custo independente
para o corte 3600.

Os painéis omitidos só nos blocos misto e novo têm índices de base
zero $0,\ldots,92,96,97$, comprimento total 512 e $t\le544$.
Restam 254 painéis com 36576 nós. Para $\|R\|\le10^{57}$, os dois
erros juntos, na matriz em coordenadas, têm norma menor que

$$
22\cdot512(10^{57}M+M^2)<5\cdot10^{-28},
\qquad M<4{,}5\cdot10^{-89}.
$$

Aqui $M$ é o limite uniforme acima para $N=600,r=12/5,t=544$ usando
$a_*$, pois $\|V^*k_t\|\le\|Q_{600}k_t\|$, $\|k_t\|<1$ e
$|s-\beta|\le22$. A norma do bloco autoadjunto puramente misto é a
norma do cruzado. Permitir nos dois blocos retidos qualquer
$\widetilde\beta_j$ dos intervalos MPFR autenticados custa menos que
$4(10^{57}+1)\sum_j (Y_j-Y_{j-1})\sup|\widetilde\beta_j-\beta_j|
<10^{-214}$, $Y_0=0$. A cabeça de 612 mantém sua regra completa
e os coeficientes exatos.

Para $z\in Y_{3600}$ usamos

$$
g_6=g(3600,4250,149/100)<1{,}3\cdot10^{-123},\qquad
g_7=g(3600,4500,49/40)<1{,}8\cdot10^{-15}.
$$

Como $Pz=0$, segue $T[z]\ge(2-c_*-\ell-22g_7-b_e)\|z\|^2
>0{,}046\|z\|^2$ para $z\ne0$. Ao cruzar $z$ com $Ax+Vy$ restam
unicamente GL144 e a borda.

## 6. Teorema condicional para a fórmula de K400

As seguintes hipóteses especificam as identificações exigidas do
[processamento S30](../NUMERIA_V186S30/PROOF_V186S30.md).

* $A^*TA\succeq\gamma_0 I$ com $0<e<\gamma_0\le1$, $R$ invertível,
  $\nu=\|R\|_F^2$, $h=(9/10)(\gamma_0-e)/\nu$ e $0<h<c\le2-c_*-\ell$.
  Aqui $h,e$ são os racionais históricos verificados nos recibos.
  O teto um para $\gamma_0$ pode ser substituído diretamente pelos
  limites de $\|R\|_F$ com a folga de quadratura abaixo.
* As matrizes reais exatas nos recintos históricos são simultaneamente
  $G=V^*V$, $C=A^*D_{\rm ret}V$ e $D=V^*D_{\rm ret}V$, sendo
  $D_{\rm ret}$ a GL144 retida com multiplicador $s-\widetilde\beta$.
  Isso inclui o cruzado entre as 150 e as 250 colunas, o sinal dos
  modos, a ordem das colunas e a mesma $R$ nas duas partes.
* Para $\mathcal E_7 f=(\sqrt{\omega_\lambda}Kf(t_\lambda))_\lambda$
  nos 2448 nós dos 17 painéis finais, $\|\mathcal E_7 A\|^2\le128$.
  O traço reportado em S16 é inferior a $0{,}37$. Requer-se conferir
  sua definição, geometria e soma dirigida antes de usá-lo aqui.

Pelas relações escalares, o código confere
$(1+10^{-128})\nu\le(1+10^{-128})(9/10)(1-e)/h<R_p^2$ com $R_0=2\cdot10^{56}$ e $R_1=7\cdot10^{53}$.
A estimativa GL144 sem símbolo e Plancherel dão
$\|\mathcal E_7 V\|^2<2$, logo
$\|\mathcal E_7[A,V]\|^2<130$ pela soma dos Grams de saída.
Nas primeiras seis bandas, para evitar perder um fator de quadratura,
use a estimativa **pontual integrada** no lado de $z$ da seção 5 e
$\|\mathcal E_{1:6}[A,V]\|^2\le(1+10^{-128})\max(\|R\|^2,1)$ no
lado finito. A folga acima absorve esse fator.

Aplicando Young aos três cruzados com $z$, com parcelas de diagonal
$0{,}01$, $0{,}015$ e $0{,}005$, resta $0{,}016$ na cauda. O custo
total em coordenadas fica limitado por

$$
\begin{aligned}
t_p={}&22^2g_6 R_p^2/0{,}01+22^2g_7\cdot130/0{,}015
      +b_e^2 R_p^2/0{,}005\\
     &+b_e(R_p+1)+5\cdot10^{-28}+10^{-214}+5\cdot10^{-18}.
\end{aligned}
$$

A segunda linha cobre a borda nos blocos misto e novo, omissões,
variação de $\beta$ e $d_0\|Ax\|^2$. A borda na cabeça faz parte
da hipótese sobre $T$. Substituímos **todo** o orçamento histórico
$e=e_{\rm far}+e_{\rm om}+10^{-11}+10^{-214}$ por essa conta.
A igualdade racional é verificada antes da comparação.

| Paridade | $e$ maior que | $t_p$ menor que | $m_p=e-t_p$ maior que |
|---|---:|---:|---:|
| par | 0,0006022047 | 0,000002366 | 0,00059983 |
| ímpar | 0,000000027892 | 0,000000007258 | 0,00000002063 |

Por ortogonalidade $\Pi_L(Ax+Vy+z)=\Pi_LVy$ para $N=1000$.
Com $a_0=\gamma_0-e$, segue em $\mathcal D$

$$
\begin{aligned}
W[Ax+Vy+z]\ge{}&
\begin{bmatrix}x\\y\end{bmatrix}^*
\begin{bmatrix}a_0 I&C\\ C^*&D+cG-eI\end{bmatrix}
\begin{bmatrix}x\\y\end{bmatrix}\\
&+m_p(\|x\|^2+\|y\|^2)+0{,}016\|z\|^2+\rho\|\Pi_LVy\|^2 .
\end{aligned}
$$

Subtraia $h$ vezes o quadrado da norma física. Como
$b_0=a_0-h\nu=a_0/10>0$, o cálculo funcional em $0\le u\le\nu$ dá
$(a_0-hu)^{-1}\le1/a_0+hu/(a_0 b_0)$. O Schur em $x$ do bloco
deslocado domina

$$
K_{400}=D+(c-h)G-eI-C^*C/a_0
-\frac{h}{a_0b_0}(RC)^*(RC).
$$

Esta é a normalização histórica, pois $2^{2k}Z^*Z=(RC)^*(RC)$ para
$Z=2^{-k}RC$. A desigualdade aplica-se à realização coerente das
matrizes nos recintos. Uma montagem só com extremos inferiores de
entradas não tem essa propriedade. Como $h<0{,}016$, tomando o ínfimo
em $x,z$ obtemos sob as hipóteses declaradas

$$
\boxed{\mathcal S_{3600}\succeq K_{400}+hG+10^{-8}I+\rho V^*\Pi_LV .}
$$

## 7. Obrigações de L2 e L3

**L2.** Falta validar a compressão da cabeça de 612 com a mesma métrica,
os termos localizados e o polo, identificar as entradas assinadas dos
blocos retidos e validar a norma do último canal na geometria correta.
Os SHA-256 de K400 coincidem entre os recibos, mas esses resumos não
determinam uma inclusão intervalar das entradas. A verificação da malha
e dos momentos também não recompõe os produtos densos.

**L3.** A inclusão $Y_{3600}\subset Y_{1000}$ implica
$\mathcal S_{1000}\preceq\mathcal S_{3600}$. O espaço intermediário
$Y_{1000}\ominus Y_{3600}$ tem dimensão 2600. Após eliminar $A$ e
$Y_{3600}$ da mesma forma física, sejam $H_m$ sua diagonal nesse
espaço e $C_m$ o cruzado de $V$ para ele. A coercividade física dá
$H_m\succeq2^{-30}I$ por ortogonalidade e

$$
\mathcal S_{1000}=\mathcal S_{3600}-C_m^*H_m^{-1}C_m .
$$

Uma condição suficiente para preservar $K_{400}+hG$ seria limitar
esse último débito por $10^{-8}I+\rho V^*\Pi_LV$. Ela continua aberta.
Há uma comparação mais fraca sob a identificação de $D,G$ e os sinais
escalares da seção 6. Por positividade da regra sem símbolo e
Plancherel, $D\preceq22(1+10^{-128})G$ e portanto $K_{400}\preceq32G$.
Assim $\mathcal S_{1000}\succeq2^{-35}K_{400}$ nessa identificação.
Essa mudança de escala não demonstra a transferência com fator um.
Para usar diretamente $T$ em L3 seriam necessários seus próprios
blocos de cauda e inversa. De $W\succeq T$ só se transportam pisos
na direção de $T$ para $W$.

As conclusões de positividade física em S37 permanecem independentes
dessas hipóteses históricas. Nenhum dos limites acima estabelece uma
extensão a janelas arbitrárias ou depende da Hipótese de Riemann.
