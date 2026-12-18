# Ponte histórica S30 e operador físico da S38

## Auditoria executada

O verificador revalidou os hashes dos dois recibos S30 no commit
`8ffa8460c06bce245d6680110699a99ece3f2bf4`, do ZIP bruto S27C e dos quatro
membros de matrizes NMRD1. A leitura por fluxo também recuperou um
intervalo de um cruzado bruto em cada paridade, com os dois extremos
diádicos exatos. O índice é $(0,0)$ nas primeiras 612 linhas de
$B_{\mathrm{new}}$, e o formato tem 762 linhas, 250 colunas e escala
$2^{-768}$. Aproximadamente, as entradas são $0{,}00153122$ no par e
$-0{,}00297363$ no ímpar. Ambos os intervalos excluem zero. As execuções
normal e `-O` produziram o mesmo JSON byte a byte.
[Extremos e hashes](S30_BRIDGE.json) · [Verificador](audit_s30_bridge.py)

## A relaxação histórica é estrita em uma direção

A S30 forma $C_{\mathrm{new}}=R^*B_0$, onde $B_0$ contém as primeiras
612 linhas de $B_{\mathrm{new}}$. Se o fator histórico $R$ é inversível,
como exige a construção S30, o cruzado é não nulo em ambas as paridades.
Isso decorre dos dados brutos autenticados acima. A conclusão refere-se
ao cruzado histórico.

No orçamento S30, ponha $a=\gamma-e>0$, $\nu=\|R\|_F^2$,
$h=9a/(10\nu)$ e $b=a-h\nu>0$. Para $x\in(0,\nu)$,
$$
\frac{1}{a}+\frac{hx}{ab}-\frac{1}{a-hx}
=\frac{h^2x(\nu-x)}{ab(a-hx)}>0 .
$$
A matriz $R^*R$ é positiva definida de ordem 612 e todos os seus
autovalores são menores que seu traço $\nu$. A majorante usada pela S30
para a inversa é, portanto, estritamente maior que
$(aI-hR^*R)^{-1}$. Se a cabeça histórica deslocada domina
$aI-hR^*R$, a perda também é estrita em relação à sua própria inversa
em qualquer direção $z$ com $Cz\ne0$. Os novos recintos brutos mostram
a existência de tal direção nas duas paridades. Logo, sob as premissas
históricas, K400 é um minorante de Schur com perda estrita. A positividade
condicional registrada para K400 não identifica a cabeça de Weil.

## A inclusão correta da parte puramente Legendre

Escreva $A_0=[E_{600},U_{600}]$, $F$ para os 400 modos seguintes e
$J=F^*U_{600}$. Seja $P=\binom{I_{600}}{0}$ e
$Z=\binom{0}{J^*}$. A síntese histórica usa
$V=F-A_0 Z$ e $S=[A_0R,V]$. Se $A_0$ é isométrica,
e $R$ inversível, a inclusão coordenada da compressão puramente
Legendre de ordem 1000 é
$$
L=\begin{pmatrix}
R^{-1}P & R^{-1}Z\\
0       & I_{400}
\end{pmatrix},
\qquad SL=[E_{600},F].
$$
Assim $L^*S^*SL=I_{1000}$. Uma cota física válida
$S^*WS\succeq h_{\mathrm{phys}}S^*S$ transferiria seu piso
$h_{\mathrm{phys}}$ a $E_{1000}$ pelo mesmo $L$.

É possível formular o cotejo em coordenadas puramente Legendre sem
formar $R^{-1}$ numericamente. Para um único minorante $W_{\rm hist}$
identificado, escreva $A=A_0^*W_{\rm hist}A_0$,
$B=A_0^*W_{\rm hist}V$ e $D_V=V^*W_{\rm hist}V$. O bloco completo
nas coordenadas históricas e sua compressão são
$$
M_{\rm hist}=
\begin{pmatrix}
R^*AR & R^*B\\ B^*R & D_V
\end{pmatrix},
\qquad
L^*M_{\rm hist}L=
\begin{pmatrix}
P^*AP & P^*(AZ+B)\\
(Z^*A+B^*)P & Z^*AZ+Z^*B+B^*Z+D_V
\end{pmatrix}.
$$
Na especificação S30, $D_V$ deve incluir o termo escalar $cG$ e as
demais parcelas localizadas pertinentes nas coordenadas corretas,
antes de tomar a perda de Schur. A ponte ainda requer recintos de
$A,B,D_V,J$ com uma única identificação de pesos, fases e débitos.
K400 já eliminou o bloco superior, motivo pelo qual a identidade
de inclusão utiliza $M_{\rm hist}$ completo.

Uma discrepância dirigida em coordenadas históricas satisfazendo
$\Delta\succeq-\varepsilon S^*S$ passa para
$L^*\Delta L\succeq-\varepsilon I$. Se a informação disponível for
apenas $\Delta\succeq-\varepsilon I$, o débito na compressão é
$\varepsilon L^*L$. A escolha da métrica faz parte da prova.


O ZIP portátil S27C fornece os dois recintos exportados de $J$ de
dimensão $400	imes12$, com SHA-256 fixados. Recalculei os intervalos
do Gram em inteiros na escala $2^{-1536}$ e apliquei Gershgorin a
$I-J^*J$ de ordem 12. O piso de $G=I-JJ^*$ é maior que $0{,}7863681692$
no par e $0{,}7835292326$ no ímpar, pois as duas matrizes de Gram têm
os mesmos autovalores não nulos. Isso verifica a métrica do recinto
portátil de maneira independente. Ainda é necessário vincular o
recinto à geometria usada em todos os blocos de $W_{\rm hist}$.

Se $r$ majora $\|R^{-1}\|^2$ e $j_2$ majora $\|J\|^2$, então
$$
\|L\|^2\le\max(r,1+rj_2).
$$
Isso segue da ortogonalidade das imagens de $P$ e de $Z$ antes de
aplicar $R^{-1}$. O JSON fornece $j_2$ dirigido nas duas paridades.
O parâmetro $r$ ainda requer uma cota para o fator histórico, caso
se use o débito em coordenadas em vez da métrica física.

## Limite independente da transferência

A parte puramente polinomial do espaço S30 é $E_{1000}$. As
direções adicionais da S30 são combinações de funções de momentos
em frequência de suporte compacto, inteiras e decrescentes ao
longo da reta no sentido de tenderem a zero. Uma combinação
polinomial seria zero pela identidade analítica e pelo decaimento.
A interseção com $E_{1050}$ é, por isso, $E_{1000}$.

Mesmo sem usar essa propriedade analítica, a dimensão do espaço
S30 é 1012 e ele contém $E_{1000}$. As condições de
ortogonalidade às 12 direções restantes impõem no máximo
12 equações aos 50 modos novos. Há pelo menos 38 direções
independentes em $E_{1050}$ ortogonais ao espaço histórico.
Uma forma de posto um apoiada numa dessas direções tem compressão
histórica nula. Esse argumento de dimensão demonstra que os
dados de compressão S30, isoladamente, são insuficientes para
controlar toda a cabeça $E_{1050}$. O orçamento exterior de
S30 foi calculado no corte 3600 e não substitui a correção
residual física no corte 1050.

O vínculo L2 permanece em aberto. Para reavaliá-lo, a próxima
verificação é comparar a compressão contínua e sua quadratura
GL144 na síntese histórica completa, com a cabeça original V97,
o fator V108, a geometria J3600, os quatro blocos consolidados
e o orçamento das 95 omissões. A revisão S37 lista os hashes de
transporte e os membros necessários. O teste S38 escolhido
revalida os blocos brutos disponíveis e os recibos, sem atribuir
aos seus hashes uma identidade analítica ausente.
[Auditoria histórica S37](https://github.com/jbarumby/scicalc/blob/9f58bce9190bdbe0f682d05a3b10869fec6ee186/NUMERIA_V186S37/replay/NUMERIA_V186S37/HISTORY.md) ·
[Prova S30](https://github.com/jbarumby/scicalc/blob/8ffa8460c06bce245d6680110699a99ece3f2bf4/NUMERIA_V186S30/PROOF_V186S30.md)
