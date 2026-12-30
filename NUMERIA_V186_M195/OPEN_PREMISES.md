# O que falta demonstrar

## Extensão uniforme

Em [UNIFORM_EXTENSION](UNIFORM_EXTENSION.md) a largura total é $L$,
$D=L+1$, $h_0=e^{-48D^2}$ e $P=\mathbf1_{(0,1)}(A_L)$.
A etapa de Schur que permanece aberta é provar, para **cada** $L\ge3{,}30$
cuja janela antiga seja positiva,
$$
 C_{L,h_0}^*A_L^{-1}P C_{L,h_0}\preceq4D^2 I .
$$
O domínio e as hipóteses da inversa estão em [RESOLVENT](RESOLVENT.md).
A integral dos Grams de projeção deve usar a mesma entrada. Uma soma
de normas com perda no número de escalas pode divergir. A lei com $t^2$
e o passo original é impossível globalmente, mesmo sendo suficiente
localmente. As estimativas são válidas até $L=3{,}38$ a partir do
piso certificado. O passo da sequência real não se acumula em largura
finita. A perda absoluta do controle de borda pode esgotar um piso.

Sem um argumento independente não se deve supor limitação em todo
compacto de larguras positivas até um possível primeiro zero. Esta
limitação, exigida uniformemente nos pontos positivos de **cada**
compacto de larguras, já equivale a RH pelo §6 de UNIFORM_EXTENSION.
A necessidade da constante específica $4D^2$ sob RH não foi demonstrada.
Uma próxima investigação é controlar diretamente a soma ponderada dos
Grams por blocos de energia, ou o termo $J_0^*M^{-1}J_0$ de RESOLVENT, §2,
evitando a perda causada pelo menor piso nas direções ortogonais.

Com um passo menor, [SAMPLING](SAMPLING.md) e seu
[refinamento](SAMPLING_REFINEMENT.md) dão uma equivalência para
$\alpha>\beta_*=1{,}1922643017850255\ldots$ com uma constante existencial.
O intervalo $1\le\alpha\le\beta_*$ fica aberto. A demonstração do piso
assintótico inferior nessa análise usa RH explicitamente. A obstrução
superior em UNIFORM_EXTENSION, §4, independe de RH.

## Déficit aritmético

A identidade da taxa de crescimento é incondicional. Um majorante
$A(T)=O_\epsilon(e^{\epsilon T})$ para todo $\epsilon>0$ implicaria
RH e dela decorre. A não negatividade eventual de $B_{\rm pr}(\log p)$
nos centros primos também é equivalente. [ARITHMETIC_DEFICIT](ARITHMETIC_DEFICIT.md)
separa o ganho incondicional na escala do teorema dos números primos,
o limite linear condicional e a varredura finita. A verificação até
$T=13$ não resolve um quantificador eventual.

## Ponte histórica

[S30_BRIDGE](S30_BRIDGE.md) distingue a positividade física da prova
de uma ordem de Loewner com a normalização histórica. Ainda é preciso
reconstruir as matrizes densas da cabeça e da extensão, localizar
os blocos e verificar o teto espectral, os canais de traço e a
aritmética nodal no mesmo espaço. O controle remoto além de 3600
é condicional. Mesmo nessas hipóteses falta absorver o débito de Schur
das 2600 dimensões intermediárias por paridade. O piso dos 1050
modos físicos de [PROOF, §7](PROOF.md) não certifica esse transporte.

Mantêm-se `S30_bridge`, `full_1050`, `L2_certified`, `L3_certified`,
`arbitrary_windows_certified` e `RH_certified` em `false`.
