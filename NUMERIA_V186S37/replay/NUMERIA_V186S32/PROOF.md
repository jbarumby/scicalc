# V186-S32 — Identidade física e cauda de Weil

## 1. Forma física e domínio

Fixe a largura racional autenticada $a$ e a paridade $p\in\{0,1\}$. Escreva
$H_p=\{f\in L^2([-a,a]): f(-x)=(-1)^p f(x)\}$, com extensão por zero, e use
$F_f(z)=\int f(x)e^{izx}\,dx$.
No semieixo positivo, $K_p$ é a transformada de cosseno ou seno com fator
$1/\sqrt\pi$. Ela é isométrica por Plancherel, inclusive para coeficientes
complexos. Para $e_n(x)=\sqrt{(2n+1)/(2a)}P_n(x/a)$, $n\equiv p\pmod 2$,
a identidade de Fourier–Legendre é
$$
K_p e_n(t)=(-1)^{\lfloor n/2\rfloor}\sqrt{2a(2n+1)/\pi}\,j_n(at).
$$
Vem de $\int_{-1}^1 P_n(x)e^{iux}dx=2i^n j_n(u)$. As fases reais seguem
a sequência $+,+,-,-$. O código confere 24 controles pela série racional
integrada independentemente.

Ponha $g_f(u)=\int f(x+u)\overline{f(x)}dx$.
Sua transformada é $h_f(z)=F_f(z)\overline{F_f(\bar z)}$. Em coordenadas
de Mellin, $l(y)=y^{-1/2}f(\log y)$ e
$\sqrt y\int_0^\infty l(vy)\overline{l(v)}\,dv=g_f(\log y)$, pela
mudança $v=e^x$. A fórmula explícita clássica aplicada primeiro a
$C_c^\infty((-a,a))\cap H_p$ dá
$$
\begin{aligned}
W_p(f)&=\sum_\rho h_f((\rho-1/2)/i)\\
&=\int_0^\infty \alpha(t)|K_pf(t)|^2dt
-\sum_{q\le 23}\kappa_q\langle f,(S_{\log q}+S_{-\log q})f\rangle
+2(-1)^p|\langle v_p,f\rangle|^2,\\
\alpha(t)&=\Re\psi(1/4+it/2)-\log\pi,\qquad
\kappa_{r^k}=\log r/\sqrt{r^k},\quad v_p=\operatorname{proj}_{H_p} e^{x/2}.
\end{aligned}
$$
$S_u$ é a translação comprimida ao intervalo. A soma em $q$ é sobre
potências primas. A autocorrelação é real e par em $H_p$, e os termos nos
dois polos vêm de $h_f(\pm i/2)$. A largura satisfaz
$\log 23<2a<\log25$, portanto a lista tem exatamente treze termos,
com 23 na borda. O desdobramento histórico $2I$ se obtém por Parseval.
Esta identidade usa os zeros no seu lugar complexo, com multiplicidade.

A extensão vale no domínio
$$
\mathscr D_p=\{f\in H_p:\int_{\mathbb R}\log(2+|t|)|F_f(t)|^2dt<\infty\}.
$$
De fato, a desigualdade sub-harmônica de valor médio controla
$|F_f(z_\rho)|^2$ pela média no disco de raio 1. A contagem incondicional
de zeros por intervalo unitário é $O(\log(2+|t|))$, pela fórmula de
Riemann–von Mangoldt. Os discos estão em $|\Im z|\le3/2$ e sua
sobreposição vertical é limitada por essa mesma ordem. Para
$|y|\le3/2$, $F_f(t+iy)$ é a convolução de $F_f$ com a transformada
de $\chi(x)e^{-yx}$ dividida por $2\pi$, onde $\chi$ é suave,
compactamente suportada e igual a 1 no intervalo. Essa família de
núcleos é uniformemente de Schwartz. Young no espaço de Fourier com
peso $\sqrt{\log(2+|t|)}$ aplica-se porque o peso de $t+u$ é
menor ou igual à soma dos pesos de $t$ e $u$. Assim
$\sum_\rho |F_f(z_\rho)|^2+|F_f(\bar z_\rho)|^2$ é limitado pela norma de
forma ao quadrado. Cauchy–Schwarz dá convergência absoluta e continuidade
da soma sobre zeros. O lado aritmético e os polos são limitados em
$L^2$, e $\alpha(t)=O(\log(2+t))$. Uma dilatação para dentro converge no
espaço de Fourier ponderado, primeiro para funções suaves e depois
pela limitação uniforme das dilatações próximas da identidade. Segue
convolução com mollificador par de suporte menor que o espaço aberto
pela dilatação. Isso dá densidade no domínio e estende a igualdade.

## 2. Cota das translações assinadas

Para o operador $A=\sum_q\kappa_q(S_{\log q}+S_{-\log q})$, escolha
um peso positivo constante $w_i$ em cada uma das $J$ células físicas
iguais. Para cada deslocamento, o recinto Arb de $\pm J\log q/(2a)$
contém-se estritamente em $(d,d+1)$. Uma célula $i$ pode então alcançar
apenas $i+d$ e $i+d+1$. Células fora do suporte têm contribuição zero.
Use $\kappa_q\le k_q/2^{48}$, com $k_q$ inteiro. O teste exato é
$$
c=\max_i\frac{\sum_{q,\pm} k_q\max(w_{i+d},w_{i+d+1})}{2^{48} w_i}.
$$
Em cada deslocamento, $2|uv|\le |u|^2w(y)/w(x)+|v|^2w(x)/w(y)$.
A simetria dos deslocamentos, seguida da soma, dá
$|\langle f,Af\rangle|\le c\|f\|^2$. O modo de propor o peso não
intervém na verificação. O certificado de 256 células para os doze
termos até 19 dá $c<4{,}77559$. Essa cota é em norma do operador físico
e usa o suporte de $f$. Por Parseval o débito escalar pode ser alocado
à densidade arquimediana $\alpha$.

## 3. Binet, borda e concentração Legendre

Em $z=1/4+it/2$, a amplitude do resto de Binet após
$\log z-1/(2z)$ é no máximo $1/(3t)$. Basta
$|z^2+u^2|\ge t/4$ e
$\int_0^\infty u/(e^{2\pi u}-1)du=1/24$. Logo
$\alpha(t)\ge L(t)=\log(t/(2\pi))-2/t^2-1/(3t)$, crescente para
$t>0$. A série de partes reais da digama dá também
$\alpha(t)\ge\alpha(0)$, com monotonicidade termo a termo.

Defina $\delta=2a-\log23$, $\Omega=150000000$, $\eta=8/15$ e
$$
q_e=\kappa_{23}(1+1/\eta),\quad
\gamma=4\kappa_{23}(1+\eta)\delta,\quad
\epsilon=\gamma\delta^2\Omega^3/(9\pi).
$$
A borda liga apenas os dois intervalos extremos de comprimento
$\delta$. O seu débito é no máximo $\kappa_{23}\|1_E f\|^2$, pela
desigualdade $2|uv|\le |u|^2+|v|^2$. Na decomposição pela banda
$[0,\Omega]$ e seu complemento, Young dá $q_e$ na banda superior
e $\kappa_{23}(1+\eta)\|1_E f_{\le\Omega}\|^2$ na banda inferior.
Por integração a partir do extremo, Cauchy–Schwarz na inversão de Fourier
e a paridade, essa última é no máximo
$\gamma|f_{\le\Omega}(a)|^2+\epsilon\|f\|^2$.
Usam-se $\|f'_{\le\Omega}\|_\infty^2\le\Omega^3\|f\|^2/(3\pi)$ e
$|f_{\le\Omega}(a)|^2\le(\Omega/\pi)\|f\|^2$.
O Arb confirma $L(\Omega)-q_e>L(4500)$ e $\Omega/\pi<48000000$.
Por isso a densidade com os débitos das translações e de alta frequência
da borda já alocados é superior a $1{,}7982$ para $t\ge4500$.
O restante da borda e o polo são debitados na forma.

Seja $Q_N$ o complemento dos primeiros $N=1050$ modos de uma
paridade. Para o corte de frequência $r=1325$, ponha
$n_0=2N+p$ e tome $X\ge ar$ dirigido com $X<n_0$. Para
$0<x\le X$, a positividade de $j_n$ para $n\ge n_0$ segue da
equação de $y=xj_n(x)$, pois $y''=(n(n+1)/x^2-1)y$ e $y,y'$
começam positivos. A recorrência da razão adjacente
$j_{n+1}/j_n=1/((2n+3)/x-j_{n+2}/j_{n+1})$, iniciada pelo
comportamento $j_{n+1}/j_n\sim x/(2n+3)$ em grau grande a $x$
fixo, limita todas as razões por $q$. Aqui $q$ é uma cota superior
dirigida para a raiz menor de $q+1/q=(2n_0+3)/X$.
A identidade $j_{n_0}'/j_{n_0}=n_0/x-j_{n_0+1}/j_{n_0}$
dá a inclinação inferior $s=n_0/X-q>0$ para o logaritmo.
Portanto
$$
|j_{n_0+2j}(at)|\le q^{2j}j_{n_0}(X)e^{-sa(r-t)}
\quad (0<t\le r).
$$
Integre o quadrado, some a série $\sum_{j\ge0}(2n_0+4j+1)q^{4j}$
e use a fórmula normalizada da primeira seção. Isso certifica
$g\ge \|1_{[0,r]}K_pQ_N\|^2$ via a norma Hilbert–Schmidt.
A âncora $j_{n_0}(X)$ usa a identidade cilíndrica
$\sqrt{\pi/(2X)}J_{n_0+1/2}(X)$. O polo ímpar deve ser debitado.
A projeção Legendre contém o Taylor de $e^{x/2}$ de grau $2N-1$
na mesma paridade. Assim
$d_p=2\|Q_N v_p\|^2$ pode ser majorado pelo resto integrado no
ímpar e posto a zero no par.

Com $L(r)$ e $\alpha(0)$ arredondados para baixo, resulta o piso
$$
W_p(f)\ \ge\
\big[L(r)-c-(L(r)-\alpha(0))g-48000000\gamma-\epsilon-d_p\big]\,\|f\|^2,
\qquad f\in Q_N H_p\cap\mathscr D_p.
$$
As cotas certificadas são $0{,}57471$ no par e $0{,}57493$ no ímpar.
A aplicação à cauda que também é ortogonal a direções enriquecidas
segue por restrição de subespaço.

## 4. Cap projetado $49/25$

A V86 dá o majorante celular $d(t)\ge(-s(t))_+$ em $[4500,21\,000\,000]$,
com $s=\alpha-2-\sum_{q\le19}2\kappa_q\cos(t\log q)$.
As 13.880.957 folhas omitidas são verificadas pelo artefato da execução
V186-M. O replay local confere proveniência, cobertura listada, digest
das folhas e o certificado correspondente. Um operador de uma célula
com peso $d$ é a integral de $d(t)|k_t\rangle\langle k_t|$,
onde $k_t(x)=\cos(tx)/\sqrt\pi$ ou $\sin(tx)/\sqrt\pi$.
Agrupe-os em $D_i$ ordinários e $D_X$ excepcional. Seja $P$ o
projetor histórico sobre 600 modos e os doze momentos de frequência
da densidade refinada, e $Q=I-P$. Para $k_i>1$,
$$
D_i\preceq k_i P D_i P+\frac{k_i}{k_i-1} QD_iQ,
\qquad
D_X\preceq P(D_X+\eta_X^{-1}D_XQD_X)P+QD_XQ+\eta_X Q,
\quad\eta_X=1/16.
$$
São duas aplicações de Young, a segunda diretamente ao termo cruzado.

O código reapura as cotas ordinárias locais por traço ou por LDL
dirigido de uma diferença deslocada, com o resto de troca pela média
celular. Em seguida majoram-se os acoplamentos por Hilbert–Schmidt,
e calcula-se a linha de Schur com pesos positivos e soma inteira.
São 5.154 blocos em cada paridade. O limite superior de
$\sum_i (k_i/(k_i-1))D_i$ é o máximo das linhas. O LDL aqui
verifica positividade da diferença deslocada. Nenhum pivô é convertido
em autovalor.

Nos três blocos excepcionais, sejam $d_X$ a densidade refinada,
$b$ o centro do bloco e $w_j=\int d_X(t)(t-b)^j k_t\,dt$ para
$j=0,\ldots,3$. Essas são as direções que integram $P$. Se $f\in QH_p$,
$K_pf$ é ortogonal em $L^2(d_X(t)dt)$ aos polinômios de grau até três.
Sua norma nessa medida é majorada pela norma do resto após subtrair
seu Taylor de grau três em $b$. O quadrado desse resto tem cota
$2a^9(t-b)^8\|f\|^2/(9\pi(4!)^2)$ por Cauchy–Schwarz no intervalo
físico. Assim a norma de $QD_XQ$ é majorada pelo oitavo momento
ponderado vezes a constante. A cota continua válida ao majorar
esse momento pelas 53 células originais, pois $0\le d_X\le d$.
O cálculo local também reproduz as 3.392 células refinadas e seus
momentos, chegando a
$$
Q\bigg(\sum_i \frac{k_i}{k_i-1}D_i+D_X\bigg)Q + \eta_X Q
\preceq c_p Q,\qquad c_0<1{,}953572905,\ c_1<1{,}953517691.
$$
Há um controle negativo para a interpretação sem $Q$. Testam-se as
funções normalizadas $k_b/\|k_b\|$ com $b=84267/16$.
Para minorar o quociente de Rayleigh basta integrar na banda
$[84258/16,84276/16]$. Em cada uma de 9.216 subcélulas, a cota
intervalar do cosseno e a monotonicidade da digama produzem uma
cota inferior de $(-s)_+$. As respostas das funções de teste são
$(a/\pi)\operatorname{sinc}(a(t-b))\pm\sin(a(t+b))/(\pi(t+b))$.
Os quocientes são superiores a $1{,}98291$ e $1{,}98269$, respectivamente.
Essa obstrução vale para a norma do déficit sem projeção.

## 5. Birman–Schwinger por uma decomposição própria

Uma segunda cota de Schur usa 512 células **e inclui 23 nos deslocamentos**,
produzindo $c_{13}<4{,}76319$. Defina a forma fechada $B$ pelo
multiplicador $\max(\alpha,5)$, pelas treze translações com seus sinais
e pelo polo positivo no par. O certificado dá
$B\succeq\beta I$, com $\beta=5-c_{13}\ge0{,}23681>4/25$.
O operador $U$ tem componente em frequência
$\sqrt{(5-\alpha)_+}K_p$ e, no ímpar, a linha
$\sqrt{2}\langle v_1,\cdot\rangle$. Segue $W=B-U^*U$ no domínio.
Nesta decomposição a borda já está nas translações. A banda negativa
fica abaixo de 1000 por Binet. O cálculo da seção 3 nesta banda dá
$$
\|UQ_{1050}\|/\sqrt\beta
\le 6{,}8362\,10^{-127}\ (p=0),\qquad
\le3{,}0597\,10^{-127}\ (p=1).
$$
São premissas certificadas para este $B,U$. A positividade integral
ainda requer $\|UB^{-1/2}\|<1$. Para a parte finita da norma, com
$P_N=I-Q_N$, é suficiente controlar $P_N B^{-1}P_N$.
Se $X:P_NH_p\to\operatorname{dom}B$ é uma proposta e $Z=P_N-BX$,
a expansão exata produz a majorante
$$
P_N B^{-1}P_N = P_N X+X^* P_N-X^*BX+Z^*B^{-1}Z
\preceq P_N X+X^* P_N-X^*BX+Z^*Z/\beta.
$$
O cálculo de um $Z^*Z$ físico e do teste estrito com as colunas
reais ainda está em aberto.

## 6. Da identidade física à matriz histórica L2

Para o projetor Legendre antigo $P_{600}P_{600}^*$, escreva
$Q_{600}=I-P_{600}P_{600}^*$ e
$U_{600}=Q_{600}W L^{-*}$ a partir do mesmo Gram de momentos.
$A_0=[P_{600},U_{600}]$ é uma isometria. Para as colunas Legendre
adicionais $F$, $F^*Q_{600}=F^*$,
$J=F^*U_{600}$ e $A_0^*F=[0;J^*]$.
Portanto $V=F-U_{600}J^*$ é ortogonal a $A_0$, e
$S=[A_0R,V]$ satisfaz
$S^*S=\operatorname{diag}(R^*R,G)$, $G=I-JJ^*$.
A transformação do cruzado $B_{\rm mix}$ é $R^*B_{\rm mix}$.

A forma da matriz histórica deve resultar da compressão do minorante
físico limitado
$$
T_{\rm GL}=2I+K_{144}-D_{\beta,144}+P_{p,0}-a_e ee^*
-\ell_p I-O_{24}-r_OP-X_{\rm nom}-c_pQ .
$$
Aqui $O_{24},X_{\rm nom}$ e $P_{p,0}$ têm suporte em $P$.
O termo de borda usa o mesmo funcional $e$ e o mesmo $a_e$ em
todos os blocos. Se $x=R^*A_0^*e$ e $y=V^*e$, as suas parcelas
são $-a_e xx^*,-a_e xy^*,-a_e yy^*$. A carga comum escalar atua
com a métrica $S^*S$. $D_{\beta,144}$ é uma subtração e suas
aproximações e reservas precisam estar ligadas às mesmas bandas.
As perdas por quadratura GL24 e GL144 devem ser computadas com seus
respectivos suportes e uma vez cada. Um débito inclusivo pela
norma de um bloco omitido cessa quando esse mesmo bloco entra
explicitamente, mantendo a reserva para os respectivos erros
analíticos. A origem da discretização e do débito de quadratura é
documentada nas versões V186-P e S30. A etapa atual reconstrói
a expressão física e a compressão algébrica. A desigualdade
$S^*T_{\rm GL}S\succeq M_{\rm comp}-eI$ ainda exige vincular a
cabeça V97, as 95 omissões, os acumulados e a montagem S30 à mesma
geometria e aos mesmos extremos. Um teste de sobreposição sozinho
é insuficiente.

Com uma cabeça finita $H$, cruzado $C$ e cauda $D\succeq dI$,
o fechamento completo da forma exige um teste estrito de
$H-C^*D^{-1}C$. Os vetores polinomiais ou trigonométricos em
intervalo finito têm transformada $O(1/t)$ por integração por
partes. Assim pertencem ao domínio de operador da parte arquimediana
e o cruzado das suas colunas é bem definido. A cota de cauda desta
etapa dá um inverso limitado para $D$ no subespaço apropriado.
O cruzado continua por certificar. Nenhum nível L2 histórico, L3,
cruzamento ou RH é promovido.

[Dados V86 e reprodução V186-M](https://github.com/jbarumby/scicalc/actions/runs/49146254803) · [Convenções V97](https://github.com/jbarumby/scicalc/tree/f0be347e9bf33ce37e1e094308253d61df189557/NUMERIA_P93V97)
