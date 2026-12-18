# V186S37 — Operador físico e complemento de Schur no corte 1050

## 1. Identidade física e domínio

Use a largura racional histórica $a$ e a extensão por zero ao
intervalo $I=[-a,a]$. Por paridade $p=0,1$, $K_p$ é a
transformada de cosseno ou seno em $t>0$ com fator
$1/\sqrt{\pi}$. É uma isometria no espaço $H_p=L^2(I)_p$.
Escreva $k_{p,t}$ para o vetor de avaliação. Seu produto
interno é
$$
\langle k_{p,t},k_{p,s}\rangle
=\frac a\pi\big[\operatorname{sinc}(a(t-s))
+(-1)^p\operatorname{sinc}(a(t+s))\big].
$$
Os cruzados entre paridades se anulam pela reflexão.
Para $e_n(x)=\sqrt{(2n+1)/(2a)}P_n(x/a)$, $n\equiv p\bmod2$,
tem-se
$$
K_p e_n(t)=(-1)^{(n-p)/2}\sqrt{2a(2n+1)/\pi}\, j_n(at).
$$
A fase do Fourier complexo é $i^n$. Uma quadratura no
painel físico $[c-h,c+h]$ transporta cada peso padrão $w_i$
para $h w_i$, em todas as entradas do produto exterior.
A auditoria independente S32 reproduz os efeitos de misturar
paridades e alterar seletivamente o jacobiano. Os arquivos
originais da S36 permanecem pendentes de autenticação.
[Controle de normalizações](../AUDIT_REPLAY_FULL/S36_COMPARISON.md)

Defina $\alpha(t)=\Re\psi(1/4+it/2)-\log\pi$.
Para $q=r^k\le23$, ponha $u_q=\log q$ e
$\kappa_q=\log r/\sqrt q$. A translação comprimida no intervalo
é $S_u f(x)=1_I(x)\widetilde f(x+u)$, com extensão por zero.
Ponha $A=\sum_{q\le23}\kappa_q(S_{u_q}+S_{-u_q})$ e
$P_{\rm polo}=2(-1)^p v_pv_p^*$, $v_p=\operatorname{proj}_{H_p}e^{x/2}$.
As doze potências até 19 e o termo 23 são os únicos ativos,
pois $\log23<2a<\log25$. A forma física é
$$
W_p[f,g]=\int_0^\infty\alpha(t)\overline{K_p f(t)}K_p g(t)\,dt
-\langle f,Ag\rangle+\langle f,P_{\rm polo}g\rangle.
$$
O sinal da soma aritmética vem da fórmula explícita.
De fato, para $F_f(z)=\int f(x)e^{izx}dx$, a transformada da
autocorrelação $g_f(u)=\int f(x+u)\overline{f(x)}dx$ é
$h_f(z)=F_f(z)\overline{F_f(\bar z)}$. Na variável de Mellin
usa-se $l(y)=y^{-1/2}f(\log y)$, com
$\sqrt y\int l(vy)\overline{l(v)}dv=g_f(\log y)$. A fórmula
explícita em funções suaves de suporte compacto dá $W_p[f,f]$
como $\sum_\rho h_f((\rho-1/2)/i)$, incluindo cada zero em seu
lugar complexo com multiplicidade. A contribuição polar utiliza
$h_f(\pm i/2)$ e a paridade, dando o sinal acima.
A extensão ao domínio da forma
$$
\mathcal D_p=\{f\in H_p:\int_0^\infty \log(2+t)|K_pf(t)|^2dt<\infty\}
$$
segue pela densidade de dilatações para dentro e mollificação
par. A contagem incondicional de zeros em faixas unitárias
$O(\log(2+|t|))$ e o valor médio sub-harmônico em discos
majoram as somas de $|F_f|^2$ nos zeros e conjugados pela
norma ponderada. Para deslocamentos verticais limitados,
essa norma é controlada pela convolução de $F_f$ com a transformada
de um corte suave multiplicado pela exponencial correspondente.
O argumento de Cauchy–Schwarz, detalhado na S32, dá convergência
absoluta da soma de produtos e permite passar ao limite.
[Prova da extensão](../NUMERIA_V186S32/PROOF.md)

Como $\alpha(t)=\log(2+t)+O(1)$ e $A,P_{\rm polo}$ são
limitados, a forma é fechada e semilimitada por baixo.
Escreva $W$ também para o operador auto-adjunto associado
à forma. A condição $\alpha K_pf\in L^2(0,\infty)$ é
suficiente para $f\in\operatorname{dom} W$. Nessa classe
a parte arquimediana age por $K_p^*M_\alpha K_p$.
Os polinômios estendidos por zero pertencem a essa classe por
integração por partes, que dá $K_pf(t)=O(1/t)$.
A afirmação suficiente de domínio evita identificar a priori
o domínio da compressão de um multiplicador não limitado com a
pré-imagem de todo o domínio de $M_\alpha$.

## 2. Blocos exatos em $N=1050$

Seja $E$ a síntese dos primeiros 1050 modos Legendre da
paridade, $P=EE^*$, $Q=I-P$. Defina
$$
H=E^*WE,\qquad C=QWE,\qquad
T\text{ associado à forma }W|_{QH_p\cap\mathcal D_p}.
$$
A partição da forma é
$\langle h,Hh\rangle+2\Re\langle y,Ch\rangle+T[y,y]$,
para $f=Eh+y$. Como as colunas de $E$ pertencem ao
domínio de operador, $C$ é limitado e essa expressão vale
em todo o domínio de forma de $T$. A restrição da forma
a $QH_p$ é fechada e densa. Equivalentemente, a subtração
dos blocos cruzados limitados de $W$ dá o operador em soma
direta $H\oplus T$.

As entradas de todos os blocos são determinadas por uma única
expressão. Para a mesma paridade e qualquer par $m,n$, use
$u=\log q$, $b=u/a$ e
$$
R_{mn}(u)=\frac{\sqrt{(2m+1)(2n+1)}}{2}
\int_{b-1}^1 P_m(x-b)P_n(x)\,dx
\quad(0\le u\le2a).
$$
Use zero fora da zona de contato. A reflexão dá a igualdade
entre os dois sentidos da translação na mesma paridade.
Assim
$$
\begin{aligned}
M_{mn}&=\alpha(0)\delta_{mn}
 +\int_0^\infty
   \frac{2e^{-u/2}}{1-e^{-2u}}\,[\delta_{mn}-R_{mn}(u)]\,du \\
 &\quad-2\sum_{q\le23}\kappa_q R_{mn}(\log q)
 +2(-1)^p\langle e_m,v_p\rangle\langle v_p,e_n\rangle .
\end{aligned}
$$
A primeira integral usa
$\psi(z)-\psi(1/4)=\int_0^\infty e^{-x/4}(1-e^{-x(z-1/4)})/(1-e^{-x})\,dx$
com parte real e $x=2u$. O numerador de contato se anula
na origem, pois $R_{mn}(0)=\delta_{mn}$.
Para $u\ge2a$, a integral arquimediana residual da massa é
$2\delta_{mn}(\operatorname{atanh}(e^{-a})+\arctan(e^{-a}))$.
Os limites entre os blocos são $2N+p$ nos índices Legendre
da paridade. No código, os cruzados e os termos em $T$
são também checados pelo núcleo logarítmico abaixo.
As fórmulas definem todos os blocos, enquanto os arquivos
numéricos guardam somente as sondas e os prefixos testados.

## 3. Núcleo logarítmico e controle das colunas cruzadas

Em cada paridade, as entradas da parte
$K_p^* M_{\log(t/(2\pi))} K_p$ valem
$$
\begin{cases}
[\psi(n+\tfrac12)+\psi(n+\tfrac32)]/2-\log(\pi a),&m=n,\$$2mm]
\sqrt{(2m+1)(2n+1)}\,/\,\bigl(|m-n|(m+n+1)\bigr),&m\ne n.
\end{cases}
$$
Para vê-lo, escreva $j_n(x)=\sqrt{\pi/(2x)}J_{n+1/2}(x)$.
Diferencie em $\lambda=1$ a identidade de Weber–Schafheitlin
$$
\int_0^\infty J_\mu(x)J_\nu(x)x^{-\lambda}dx
=\frac{\Gamma(\lambda)\,
\Gamma((\mu+\nu-\lambda+1)/2)}
{2^\lambda\,
 \Gamma((-\mu+\nu+\lambda+1)/2)
 \Gamma((\mu+\nu+\lambda+1)/2)
 \Gamma((\mu-\nu+\lambda+1)/2)}.
$$
A diferenciação é legítima por dominação em torno de
$\lambda=1$. Fora da diagonal, para $m>n$ e
$k=(m-n)/2$, o inverso de $\Gamma(1-k)$ tem derivada
$(-1)^{k-1}(k-1)!$ em seu argumento. O sinal que resta na
integral logarítmica cancela a fase relativa $(-1)^k$.
Na diagonal, a derivada logarítmica de $\Gamma(\lambda)/2^\lambda$
e dos três fatores de denominador dá a primeira linha.
A troca $x=at$ contabiliza o termo escalar.

Para o restante $\epsilon(t)=\alpha(t)-\log(t/(2\pi))$,
Binet dá $|\epsilon(t)|\le 2/t^2$ em $t\ge1$.
Em $z=1/4+it/2$, no intervalo $0\le u\le t/4$ vale
$|u^2+z^2|\ge t^2/8$. Junto com
$\int_0^\infty u/(e^{2\pi u}-1)du=1/24$, isso limita a
primeira parte do resto por $2/(3t^2)$.
Na faixa $u\ge t/4$, use $|u^2+z^2|\ge t/4$.
O resto ali é majorado por
$$
\frac8t\frac{e^{-\pi t/2}}{1-e^{-\pi t/2}}
  \left(\frac{t}{8\pi}+\frac1{4\pi^2}\right).
$$
Para $t\ge1$, $1/(1-e^{-\pi t/2})<4/3$,
$t e^{-\pi t/2}<1/4$ e $t^2e^{-\pi t/2}<1/4$.
Acrescentar $1/(8t^2)$ pela diferença de logaritmos e
$1/(2t^2)$ pela parte real de $1/(2z)$ deixa o teto
de $2/t^2$. Abaixo de 1, use
$|\epsilon(t)|\le10+|\log t|$ e a majorante
$|j_n(at)|\le(at)^n/(2n+1)!!$, da representação integral
de Poisson. As normas Hilbert–Schmidt abaixo de 1000 usam
também a concentração evanescente V85. Acima de 1000 o
multiplicador fica abaixo de $2\cdot10^{-6}$ em módulo.
O resultado dirigido é
$\|M_\epsilon K_pQ\|\le2{,}00001\cdot10^{-6}$ em ambas as
paridades. Para um par de modos com ao menos um modo da
cauda isso controla o erro de substituir a digama pelo
núcleo logarítmico. Na matriz do cruzado inteiro do piloto
o mesmo limite é em norma de operador, cobrado uma vez.

Na parte aritmética, os coeficientes de $Ae_m$ são
integrais polinomiais nos suportes truncados. Primitivas
de Legendre e convolução polinomial permitem avaliá-las
com intervalos. A norma completa de $A$ no piloto vem da
integração exata por pedaços de todos os produtos combinados.
Parseval subtrai o Gram das primeiras $N$ coordenadas e das
linhas explicitamente capturadas na cauda, deixando o Gram
da parte restante. Nas linhas capturadas, o cálculo soma
a contribuição logarítmica e a aritmética com sinal
antes de formar o produto exterior. Isso preserva cancelamentos
entre as potências primas e entre as duas partes da forma.

Nas linhas além do último grau capturado, a entrada
logarítmica tem denominador $n(n+1)-m(m+1)$. Separe a
direção $(\sqrt{2m+1})_m$ pelo termo
$1/[n(n+1)]$. A soma de
$(2n+1)/(n^2(n+1)^2)$ sobre todos os graus a partir de
$l$ é $1/l^2$, por telescopagem. Uma aplicação de Young
entre a parte de posto um e o resto dá uma majorante
matricial. Combinar, por Young, com o Gram espacial restante
e depois com a norma do erro da digama e do polo cruzado
produz $C_{\rm pilot}^*C_{\rm pilot}\preceq G$.
As sondas de $T$ calculadas separadamente usam a mesma forma.
Nenhum menor pivô é interpretado como piso de autovalor.

## 4. Cota da cauda e inversa ponderada

Adote a cota física de translações por pesos espaciais
comuns da auditoria S32, $c<4{,}702518$ para as treze
potências primas em conjunto. Majorando o déficit
arquimediano de baixa frequência com o traço evanescente,
obtém-se $T\succeq d_p I$ com
$d_0=0{,}65752$, $d_1=0{,}65799$.
A prova conserva ainda a parcela crescente
$[L(t)-L(1338)]_+$ da cota de Binet no semieixo de alta
frequência, onde $L(t)=\log(t/(2\pi))-2/t^2-1/(3t)$.
Escrevendo $g_{p,s}$ para a cota de concentração abaixo de
$s=1300$, pode-se acrescentar $\rho=2^{26}$ nessa banda e
deduzir $\rho g_{p,s}$ da parte constante. O multiplicador
$$
m_p(t)=d_p-\rho g_{p,s}+[L(t)-L(1338)]_+
          +\rho\,\mathbf 1_{[0,s]}(t)
$$
tem parte constante positiva e
$T\succeq QK_p^*M_{m_p}K_pQ$ em ordem de formas.
A diferença de Binet é posta a zero abaixo de 1338.
Esta prova usa os primos e o termo de borda 23 na mesma
soma espacial. O polo negativo já entra na desigualdade
de $T$; seu cruzado com a cabeça continua a ser um bloco
distinto do mesmo operador. O cap localizado $49/25$ da
V87 pertence à rota histórica. Os testemunhos em $Q_{1050}$
do pacote anterior refutam transferi-lo com a reserva $1/16$.
[Prova da cauda física](../AUDIT_REPLAY_FULL/HYBRID_PROOF.md) ·
[Escopo do cap](../AUDIT_REPLAY_FULL/AUDIT_CHAIN.md)

Para qualquer coluna de ensaio $X$ no domínio de $T$,
seja $Y=C-TX$. Expandindo $Y^*T^{-1}Y$ obtém-se
$$
C^*T^{-1}C=C^*X+X^*C-X^*TX+Y^*T^{-1}Y.
$$
Se $Y=QK_p^*R$, a caracterização variacional de $T^{-1}$
e Cauchy–Schwarz com peso $m_p$ dão
$$
Y^*T^{-1}Y\preceq\int_0^\infty R(t)^*R(t)/m_p(t)\,dt .
$$
Subtrair de $R$ uma resposta $K_pE Z_0$ preserva $Y$,
permitindo centrar o multiplicador sem alterar o cruzado.
O teste por frequência usa $X=0$, resposta oscilatória com sinal
em cada célula e uma cota de variação para a banda infinita.
Ele é executado independentemente do teste matricial de Parseval.
A coerção alternativa do operador físico com
$\max(\alpha,5)$ também é válida, pois $B\ge (5-c)I$.
A cota anterior de aproximadamente $0{,}23682$ pertence à
decomposição da S32. A cota refinada dá $B\succeq0{,}29748I$
para o mesmo $B$ físico. A identificação com S27B e os
canais originais da S28 continua pendente.


### Separação ponderada dentro de $Q_{1050}$

Sejam $Q_a$ os primeiros 1.024 modos **da cauda** e
$Q_b=Q-Q_a$. Isso conserva os primeiros 1.050 modos na
cabeça. Em $s=2500$ tome
$\zeta\le L(s)-L(1338)$ e $g_b\ge\|1_{[0,s]}K_pQ_b\|^2$.
A cota de Binet que acompanha $d_p$ dá
$T\succeq d_p Q+\zeta QK_p^*1_{[s,\infty)}K_pQ$.
Para $y=y_a+y_b$, a concentração abaixo de $s$ satisfaz
$$
\|1_{[0,s]}K_py\|^2\le
(1+\theta)\|y_a\|^2+(1+1/\theta)g_b\|y_b\|^2 .
$$
Isso vem de Young e dos limites de concentração em cada
parcela. Por Parseval, segue
$$
T\succeq d_a Q_a+d_b Q_b,\quad
d_a=d_p-\theta\zeta,\qquad
d_b=d_p+\zeta(1-(1+1/\theta)g_b).
$$
Para $\theta=1/64$, o Arb dá $d_a>0{,}6477$ e
$d_b>1{,}2827$ no par, e $d_a>0{,}6482$,
$d_b>1{,}2832$ no ímpar. Usam-se os extremos exatos no
cálculo. Inverter a desigualdade em $QH_p$ dá uma
majorante em ordem de Loewner para $T^{-1}$. O Gram
capturado, que retém as fases e os sinais, é dividido
por $d_a$, e o Gram restante por $d_b$. Somente
o erro em norma da digama e do polo usa a maior das
duas inversas, aplicado com Young à soma das respostas.

O prefixo físico certificado aumentou de 4/5 modos
par/ímpar com 128 linhas capturadas para 5/6 com 512 linhas.
A cota ponderada com 1.024 linhas confirmou 5/6 e permitiu
certificar pisos estritos por Cholesky deslocada e pela
congruência física. A cabeça isolada de oito modos
também passou na Cholesky dirigida. Os prefixos com
seis modos de cabeça no par e sete no ímpar ficaram
inconclusivos nos orçamentos de acoplamento testados.
Em cada um dos seis pesos candidatos, o recinto do primeiro
pivô problemático do **minorante de Schur** ficou estritamente
abaixo de zero. Esse diagnóstico afasta a largura dos
intervalos como causa da falha nesses testes. Os pivôs são
do minorante computado, e a matriz exata de Schur física
pode ser maior em ordem de Loewner.
[Diagnóstico dos próximos prefixos](evidence/NEXT_PREFIX.json) · [Recintos da partição](evidence/ANISOTROPIC.json) ·
[Congruência e pisos físicos](evidence/EXTENDED_CONGRUENCE.json)

## 5. Schur e posição dos certificados

Nas colunas selecionadas, $T\succeq d_p I$ e
$C_{\rm pilot}^*T^{-1}C_{\rm pilot}\preceq G/d_p$.
O certificado usa fatoração intervalar de $H_{\rm pilot}-G/d_p$.
Um teste independente de Sylvester emprega os determinantes
principais após deslocar por $\sigma I$, fornecendo
$H_{\rm pilot}-C_{\rm pilot}^*T^{-1}C_{\rm pilot}\succeq\sigma I$.
A congruência exata é
$$
W_{\rm pilot}[h,y]
=\langle h,(H_{\rm pilot}-C_{\rm pilot}^*T^{-1}C_{\rm pilot})h\rangle
+T[y+T^{-1}C_{\rm pilot}h,y+T^{-1}C_{\rm pilot}h].
$$
Portanto $\min(\sigma,d_p)/(1+\sqrt{\|G\|}/d_p)^2$
é um piso físico no subespaço do piloto mais todo $QH_p$.
Aqui todo o complemento infinito entra de fato. As direções
finitas situadas entre o piloto e o corte de 1050 continuam
fora do certificado. Em particular, aumentar o número de
linhas capturadas da cauda refina a cota e preserva o corte $N$.

A identidade numérica da S30 requer o minorante e os dados
históricos descritos na auditoria de vínculo. A S30 calcula
um minorante de Schur condicional em outra geometria e envolve
débitos para outro corte exterior. O controle de quadratura
desta etapa separa a regra exata da aplicação aos blocos
históricos. As sondas de $M$ e os testes acima usam
diretamente os termos físicos, sem cobrar a quadratura ou a
localização históricas outra vez. Os indicadores L2, L3 e RH
permanecem falsos.
[Auditoria do vínculo S30](HISTORY.md) · [Inventário de premissas](OPEN_PREMISES.md)
