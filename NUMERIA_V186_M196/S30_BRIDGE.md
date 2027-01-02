# A forma física de S37 e as obrigações de S30

Todas as seções usam a semilargura racional exata de S37 em cada paridade $p=0,1$.
A [auditoria](bridge196.py) autentica a geometria e os recibos e recalcula as desigualdades escalares.
Os dois [cálculos de reserva](reserve196.py) refazem a aritmética física.
Este argumento não transfere nenhuma matriz para uma janela de outra largura.

## 1. A restrição de M128 a M96

Usamos a [M128 certificada](../NUMERIA_V186_M104/README.md) com a
[convenção de M53](../NUMERIA_V186_M53/PROOF.md). Em $H=L^2([-a,a])_p$,
$E_h$ sintetiza os modos $e_{2j+p}(x)=\sqrt{(4j+2p+1)/(2a)}P_{2j+p}(x/a)$
para $0\le j<h$. Escrevemos $Q_j=I-E_jE_j^*$.
A forma $W$ e seu domínio logarítmico $\mathcal D$ são os de
[M193](../NUMERIA_V186_M193/AUDIT.md). A cauda histórica começa em 600.

A inclusão $I_{96}x=(x,0_{32})$ preserva a norma e $E_{128}I_{96}=E_{96}$.
Para todo $u\in Q_{600}H\cap\mathcal D$, temos identicamente

$$
 W[E_{96}x+u]=W[E_{128}I_{96}x+u].
$$

Em particular, valem o mesmo piso físico e, tomando o ínfimo em $u$,
o mesmo piso do Schur. O bloco de cauda fica fixo e o cruzado só perde
as últimas 32 colunas. Na prova por minorante, a compressão de uma
desigualdade de formas mantém seu sentido e todas as parcelas da mesma
geometria auxiliar. Não se recalcula Woodbury por prefixo.
A conclusão exclui $96\le j<600$. Uma cauda iniciada em 96 exigiria
outra prova.

O verificador original aprova a cadeia $52,\ldots,128$ em ambos os
setores e a linha 96 do próprio cálculo dá ainda um piso melhor.
Os limites abaixo são arredondados para baixo.

| Paridade | Piso de 128 herdado em 96 | Piso próprio da linha 96 |
|---|---:|---:|
| par | $6{,}6859\cdot10^{-101}$ | $2{,}1107\cdot10^{-89}$ |
| ímpar | $2{,}8570\cdot10^{-97}$ | $1{,}7329\cdot10^{-85}$ |

Assim a proposição física M96 decorre por restrição sem nova execução
de dimensão 96. O argumento não reproduz os valores de outro algoritmo
ou de outros parâmetros de localização, como os do antigo expansor M53.

## 2. Uma reserva que começa em 600

Na [montagem M193](../NUMERIA_V186_M193/PROOF.md), denotemos por
$\delta_p=2^{-376+12p}$ o piso de cabeça e por $d=2^{-30}$ a reserva em
$Q_{193}$. Aplicamos a montagem à forma

$$
 W'=W-bQ_{600},\qquad b=1/16.
$$

A mudança aparece em um único lugar da contabilidade. O débito comum
em $Q_{193}$ aumenta de $b$, seguido da devolução exata de $bI$ no
bloco $193\le j<600$. De fato $Q_{193}=Q_{600}+\sum_{j=193}^{599}e_{2j+p}e_{2j+p}^*$.
Os pivôs nas duas bandas $[600,3000)$ e $[3000,6000)$ são recalculados,
assim como o piso exterior em $[6000,\infty)$ e as parcelas que usam
esses pisos. O resolvente de sexta ordem, as colunas e o espaço de
testes são conservados. A nova proposta diádica de tamanho $960\times600$
é verificada substituindo-a na forma original com esse deslocamento.

Se $N$ é o minorante finito resultante, o teste de Gram de M193 na
matriz completa certifica, por paridade,

$$
 W[f]\ge N[E_{600}^*f]+d\|Q_{193}f\|^2+b\|Q_{600}f\|^2,
 \qquad N\succeq\delta_p I_{600}.
$$

Em particular a estimativa anterior de M193 continua válida. O termo
$b$ vem de um novo cálculo independente da recuperação por localização
em M195. A coincidência numérica com o parâmetro de Young de M195
não autoriza somar os dois minorantes.

## 3. Schur físico e métrica localizada

Escreva $\lambda=d+b$. A desigualdade anterior implica em particular

$$
 W\succeq\delta_p E_{193}E_{193}^*
    +d(Q_{193}-Q_{600})+\lambda Q_{600}.
$$

Segue a positividade física de 1050 modos com os cruzados mesmo
eliminando por ínfimo toda a cauda $Q_{1050}$. Em coordenadas ortonormais
valem os pisos $\delta_p,d,\lambda$ em blocos de tamanhos $193,407,450$.

Usamos agora as [definições localizadas de M195, §1](../NUMERIA_V186_M195/S30_BRIDGE.md).
$U$ sintetiza os doze momentos ortonormalizados módulo $E_{600}$,
$A=[E_{600},U]R$ com $R$ invertível, $P$ projeta sobre sua imagem.
$F_N$ sintetiza os modos $600\le j<N$, $V_N=(I-P)F_N$,
$G_N=V_N^*V_N$ e $Y_N=Q_NH\cap U^\perp$.
Para $V=V_{1000}$, $G=G_{1000}$, temos

$$
 \mathcal S_M[y]=\inf_{x\in\mathbb C^{612},\,z\in Y_M\cap\mathcal D} W[Ax+Vy+z]
 \ \ge\ \lambda G[y],\qquad M\ge1000.
$$

De fato $Vy\in Q_{600}H$ é ortogonal a $Q_{600}Ax$ e a $z$.
A mesma conta com $N=1050$ e $M\ge1050$ dá $\lambda G_{1050}$.
A reconstrução de [M193](../NUMERIA_V186_M193/BRIDGE.md) dá
$G\succeq(41/50)I$ e $G_{1050}\succeq(79/100)I$.
As 450 coordenadas localizadas exigem 50 colunas além das 400 de
S30. As matrizes históricas dessas colunas e seus cruzados não são
fornecidas pela positividade física.

## 4. Controle físico dos 2600 modos intermediários

A minimização que define $\mathcal S_{3600}$ admite como ensaio
$f=F_{1000}y$, pois $f=Vy+PF_{1000}y$. Majoramos $W[f]$ para
$\|y\|=1$. Na transformada de seno ou cosseno $K$ de M193, o símbolo
arquimediano satisfaz, para $t\ge0$ e $T=1\,500\,000$,

$$
 \alpha(t)\le B(t)=\log\frac{7+t}{2\pi}+\frac4{507}
 \le B(T)+\log^+(t/T).
$$

Na primeira desigualdade, aplicar três recorrências à digama, com
partes reais dos recíprocos positivas. Em $z=13/4+it/2$ descartar
$-\Re(1/(2z))$ e limitar o resto de Binet por
$1/(12(\Re z)^2)=4/507$, como na M195, §3. Temos
$|f(a)|+|f(-a)|\le B_0$ e $\|f'\|\le D_0$, onde, somando sobre
$m=2j+p$, $600\le j<1000$,

$$
 B_0^2=\frac2a\sum_m(2m+1),\qquad
 D_0^2=\frac1{2a^2}\sum_m(2m+1)m(m+1).
$$

Basta Cauchy–Schwarz e $\int_{-1}^1(P_m')^2=m(m+1)$, que se obtém
expandindo $P'_m=\sum_{i<m,\ i+m\ {\rm ímpar}}(2i+1)P_i$.
Integrando por partes e aplicando Plancherel à derivada na janela,
com a paridade trocada,

$$
 \int_T^\infty \log(t/T)|Kf(t)|^2dt
 \le \frac{2B_0^2}{\pi T}+\frac{D_0^2}{\mathrm e T^2}.
$$

Aqui usamos $\int_T^\infty \log(t/T)t^{-2}dt=1/T$ e
$\sup_{t\ge T}\log(t/T)t^{-2}=1/(2\mathrm e T^2)$.
O teto espacial $c_0$ da [auditoria M193, §2](../NUMERIA_V186_M193/AUDIT.md)
vale em módulo, aplicando o argumento dos pesos a $|f|$. O polo custa
no máximo $4a e^a((a/2)^{1200}/1200!)^2$, por Taylor e $Q_{600}f=f$.
Com essas parcelas o limite de $W[f]$ calculado em Arb fica abaixo de
$22\cdot41/50$ em ambos os setores. Logo

$$
 \lambda G\preceq\mathcal S_{1000}\preceq\mathcal S_{3600}
 \preceq22G,\qquad
 \boxed{\mathcal S_{1000}\succeq\mathcal S_{3600}/352}.
$$

A inclusão dos espaços de ensaio justifica a ordem central.
$Y_{1000}\ominus Y_{3600}$ tem dimensão 2600, pela independência
dos doze momentos módulo cada $E_N$. As projeções finitas preservam
$\mathcal D$ e os ínfimos são atingidos por coercividade da forma
fechada. Após a eliminação de $A$ e $Y_{3600}$ na forma física, sejam
$H_m$ o bloco intermediário e $C_m$ o cruzado das 400 colunas para
ele. Por ortogonalidade e §3 temos $H_m\succeq\lambda I$. Assim

$$
 C_m^*H_m^{-1}C_m=\mathcal S_{3600}-\mathcal S_{1000}
 \preceq(351/352)\mathcal S_{3600}.
$$

É um limite no próprio complemento de Schur físico. A transferência
com fator um de um minorante dado de $\mathcal S_{3600}$ exigiria
controlar o débito pela **folga** do minorante.

## 5. Última banda GL144 controlada pela energia física

Escreva $\mathcal E_7 f=(\sqrt{\omega_\nu}Kf(t_\nu))_\nu$ para os
2448 nós GL144 nos 17 painéis de 4250 a 4500 de S27C. É um operador
discreto. O [programa](channel196.py) regenera a reserva e a matriz
$N$ da seção 2. Calcula ainda, para $H_7=\mathcal E_7 E_{600}$,
o Gram com **todas** as colunas de $H_7$. No painel $[l,r]$, no nó
padrão $x$ de peso $w$, a entrada da coluna $j$ é

$$
 (-1)^j\sqrt{(r-l)w\,a(2m+1)/\pi}\ j_m(z),\quad
 z=a(l+r+(r-l)x)/2,\quad m=2j+p .
$$

É a normalização de M195, §1, incluindo o jacobiano do painel.
A recorrência esférica parte de $\sin z/z$ e $(\sin z/z-\cos z)/z$
e é confrontada em três colunas por painel com
$\sqrt{\pi/(2z)}J_{m+1/2}(z)$. A aritmética dos nós e das linhas usa
1024 bits, a do Gram usa 640. O segundo teste de resíduo matricial a
1536 bits em cada paridade prova

$$
 N-H_7^*H_7/512\succeq\delta_p I .
$$

Os arquivos de canal vinculam o cálculo da reserva pelo SHA-256.
O primeiro e o segundo testes usam o mesmo $N$. Para $P_0=E_{600}E_{600}^*$
segue do segundo

$$
 W[f]\ge \|\mathcal E_7 P_0f\|^2/512+\lambda\|Q_{600}f\|^2.
$$

Pela prova GL144 sem símbolo de M195, §3, e por Plancherel,
$\|\mathcal E_7\|^2\le 1+\epsilon$, $\epsilon=10^{-128}$. Logo,
pela desigualdade triangular e Cauchy–Schwarz com pesos,

$$
 \boxed{\|\mathcal E_7 f\|^2\le
 (512+(1+\epsilon)/\lambda)W[f]\le529 W[f]}.
$$

Esta é uma cota relativa incondicional em S37, válida em particular
para $f$ com cruzados. Não se usou o traço informado por S16.

## 6. O que é preciso identificar em K400

Na notação da [M195, §§4–7](../NUMERIA_V186_M195/S30_BRIDGE.md)
e da [S30, §3](../NUMERIA_V186S30/PROOF_V186S30.md), ponha

$$
 a_0=\gamma_0-e,\quad \nu=\|R\|_F^2,\quad
 h=(9/10)a_0/\nu,\quad b_0=a_0-h\nu,
$$

$$
 K_{400}=D+(c-h)G-eI-C^*C/a_0
 -\frac{h}{a_0 b_0}(RC)^*(RC).
$$

Considere primeiro as seguintes hipóteses reduzidas.

* $G=V^*V$ e $D=V^*D_{\rm ret}V$ são as realizações exatas coerentes
  nos recintos históricos. $D_{\rm ret}$ é a GL144 retida com símbolo
  $s-\widetilde\beta$, incluindo as duas partes do bloco $150+250$ e seu
  cruzado. $s$ contém as doze potências regulares até 19. Os intervalos
  de $\widetilde\beta$ são os de S27C.
* $0<h<c\le2-c_*-\ell$, $e,a_0,b_0>0$, com o teto de referência $c_*$
  de V87 e $\ell=2\cdot10^{-122}$ de M195. Neste passo basta que os
  débitos de Gram na fórmula sejam positivos semidefinidos.

O símbolo regular tem o limite superior $14{,}811$ em $[0,4500]$.
Para obtê-lo, o código usa $B(4500)-2$ para a parte arquimediana.
Para cada $r=2,3$ limita conjuntamente
$-2\log r\sum_{k:\,r^k\le19}r^{-k/2}T_k(x)$ em $4096$ células
cobrindo $[-1,1]$. A recorrência dos polinômios de Chebyshev $T_k$
usa a mesma variável $x=\cos(t\log r)$ em todas as potências.
Os primos maiores entram por módulos. A regra positiva sem símbolo
custa até $1+\epsilon$. Mesmo permitindo $10^{-12}$ de acréscimo no
símbolo, que cobre a incerteza em $\widetilde\beta$, a auditoria
obtém, com $\rho=1023/16384$ e a projeção de M195 de posto ao menos 334,

$$
 K'=K_{400}+hG+\rho V^*\Pi_LV\preceq15G\preceq15I.
$$

De fato $0\le V^*\Pi_LV\le G$, $c+\rho\le 2-c_*+\rho$ e a estimativa
usa apenas o bloco novo e os sinais dos débitos. Isto já implica
**sob as hipóteses reduzidas** $\mathcal S_{1000}\succeq K'/240$,
pois $240\lambda>15$.

Para a comparação remota mais forte da próxima seção, acrescentar
precisamente as seguintes hipóteses.

1. A cobertura espectral V86 e o teto de S32 na geometria de M195,
   §4, que permitem usar seu operador $T$ e a recuperação de posto.
2. A identificação da cabeça $A^*TA\succeq\gamma_0 I$ com o mesmo
   $R$ invertível e os mesmos coeficientes de borda, polo, localização
   e quadratura da M195. Valem as relações acima para $\nu,h,a_0,b_0$
   com $e,h$ dos recibos.
3. A identificação simultânea $C=A^*D_{\rm ret}V$ com as outras
   matrizes, incluindo sinais, ordenação e normalização do produto $RC$.

Dispensamos o teto auxiliar $\gamma_0\le1$, qualquer teto numérico
separado para $\|R\|$ e a condição sobre o traço do último canal.
Nenhuma dessas dispensas identifica por si só os blocos históricos.

## 7. Transferência remota sob as hipóteses da seção 6

Sejam $f=f_0+z$, $f_0=Ax+Vy$, $z\in Y_{3600}\cap\mathcal D$.
Refinamos o limite $g(N,Y,r)$ de [M195, §5](../NUMERIA_V186_M195/S30_BRIDGE.md).
No contorno $x/a=(w+w^{-1})/2$, $|w|=r>1$, ponha
$\xi=at(r-r^{-1})/2$. Para cada onda plana o módulo médio é

$$
 \frac1\pi\int_0^\pi e^{\xi\cos\theta}\,d\theta
 \le e^\xi\sqrt{\frac{\pi}{8\xi}},
$$

pois $1-\cos\theta\ge2\theta^2/\pi^2$ em $[0,\pi]$.
O limite vale também para seno e cosseno por linearidade e módulos.
Na fórmula integral do coeficiente de Chebyshev basta este módulo
médio em lugar do supremo. Para a energia nos painéis $t_0\le t\le Y$,
$t_0>0$, ganha-se portanto o fator
$\pi/(4at_0(r-r^{-1}))$ multiplicando $g(3600,Y,r)$.
O majorante restante continua exponencial e a regra GL positiva
continua abaixo da integral desse majorante pelo resto de Hermite.
Pode-se usar a integral desde zero para majorar a soma restrita.

Nas seis primeiras bandas usamos $r=149/100$ e somamos o limite
original até 4000 com o refinado de 4000 a 4250. Na última usamos
$r=49/40$ de 4250 a 4500. Para a aplicação de avaliação discreta
$\mathcal E_{1:6}$ das primeiras bandas e para $\mathcal E_7$,

$$
 \|\mathcal E_{1:6}z\|^2\le g_6\|z\|^2,\quad
 \|\mathcal E_7 z\|^2\le g_7\|z\|^2,\qquad
 g_6<1{,}87\cdot10^{-127},\quad g_7<5\cdot10^{-19}.
$$

A projeção $\Pi_L$ de M195 anula $Ax$ e $z$.
Daquela etapa temos $W[f]\ge T[f]+\rho\|\Pi_LVy\|^2-d_0\|Pf\|^2$
e $T[z]\ge0{,}046\|z\|^2$. Cobrimos os três cruzados com $z$ pelos
mesmos pesos de Young $0{,}01$, $0{,}015$ e $0{,}005$.
Escreva $\tau=22^2g_7/0{,}015<1{,}61\cdot10^{-14}$.
Na última banda o custo contra $f_0$ fica limitado por

$$
 \tau\|\mathcal E_7 f_0\|^2
 \le 1058\tau W[f]+2\tau g_7\|z\|^2
$$

pela seção 5. A diagonal remota conserva
$0{,}016-2\tau g_7>0{,}015>h$.

Para as demais perdas usamos $\|Ax\|^2\le\|f_0\|^2\le W[f]/\delta_p$
e $\|Vy\|^2\le W[f]/\lambda$, pelas ortogonalidades da seção 3.
Sejam $u=(\delta_p\lambda)^{-1/2}$,
$M=4{,}5\cdot10^{-89}$ e $b_e=2{,}006\cdot10^{-76}\cdot48\,000\,000$.
A soma da coluna direita da tabela define $\eta_p$.

| Parcela | Coeficiente de $W[f]$ |
|---|---:|
| Seis bandas, por Plancherel e GL144 | $22^2 g_6(1+\epsilon)/(0{,}01\delta_p)$ |
| Última banda | $1058\tau$ |
| Borda com $z$ | $b_e^2/(0{,}005\delta_p)$ |
| Borda nos blocos misto e novo | $b_e(2u+1/\lambda)$ |
| Omissões de comprimento total 512 | $22\cdot512(2Mu+M^2/\lambda)$ |
| Variação de $\beta$ nos blocos retidos | $10^{-210}$ |
| Resto da recuperação | $2^{-60}$ |

Nas omissões, $|\langle k_t,Vy\rangle|\le M\|Vy\|$ por $Vy\in Q_{600}H$,
e $\|k_t\|\le1$. A borda já está incluída na cabeça.
Para a variação de $\beta$, substitua na cota de M195, §5, o fator
$10^{57}+1$ por $u+1/\lambda$, menor que $10^4(10^{57}+1)$.
O último custo usa $d_0/\delta_p<2^{-60}$. Esses custos **substituem**
todo o débito histórico $e$ na passagem da forma física à matriz.
Obtemos

$$
\begin{aligned}
 (1+\eta_p)W[f]\ \ge{}&
 \gamma_0\|x\|^2+2\Re\langle x,Cy\rangle+D[y]+cG[y]\\
 &+\rho\|\Pi_LVy\|^2+0{,}015\|z\|^2 .
\end{aligned}
$$

Separando $e(\|x\|^2+\|y\|^2)$ para recuperar a fórmula de S30 e
retirando $h\|f\|^2$, o bloco em $x$ fica
$a_0 I-hR^*R\succeq b_0 I$. Pelo cálculo funcional,
$(a_0 I-hR^*R)^{-1}\preceq I/a_0+hR^*R/(a_0 b_0)$.
O mínimo em $x$ do bloco deslocado domina $K_{400}[y]$.
Restituindo $hG[y]$ e tomando o ínfimo em $x,z$ obtemos
$(1+\eta_p)\mathcal S_{3600}\succeq K'+eI$. Por $K'\preceq15I$,

$$
 \boxed{\mathcal S_{3600}\succeq K_{400}+hG+\rho V^*\Pi_LV
          +\frac{e-15\eta_p}{1+\eta_p} I}.
$$

| Paridade | $\eta_p$ menor que | Margem final maior que |
|---|---:|---:|
| par | $1{,}44\cdot10^{-9}$ | $0{,}00060218$ |
| ímpar | $1{,}78\cdot10^{-11}$ | $2{,}76\cdot10^{-8}$ |

Os custos físicos são estimados em relação à energia do **mesmo**
$f$. As duas reservas das seções 2 e 5 não são acrescentadas à
diagonal de $T$. O termo $\eta_p W[f]$ muda de lado antes da minimização.

## 8. O que permanece aberto

A auditoria autentica as fontes de M195 e reproduz os cálculos
escalares anteriores, inclusive a comparação com os recibos de S16.
O traço histórico não é refeito. A desigualdade de canal da seção 5
o substitui na nova demonstração. Continua faltando comprovar a
cobertura espectral completa e a identificação das matrizes da seção 6
com os recintos originais. Os hashes das matrizes não verificam essas
inclusões. A seção 4 trata dos 2600 modos no operador físico, mas a
estimativa de custo relativo ainda não os absorve pela margem da
seção 7. Essa última absorção daria uma condição suficiente para
$\mathcal S_{1000}\succeq K_{400}+hG$ sob as hipóteses da ponte.

Portanto a prova física dos 1050 modos, a restrição M128 para M96 e
o controle do canal discreto em S37 convivem com obrigações históricas
pendentes. Permanecem falsos os indicadores da ponte, de 1050 na
formulação histórica, de L2, L3, RH e de janelas arbitrárias.
