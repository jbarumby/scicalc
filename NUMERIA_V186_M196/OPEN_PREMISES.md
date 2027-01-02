# M196 · Premissas que ainda exigem prova

Os campos `RH_certified`, `L2_certified`, `L3_certified`,
`S30_bridge`, `full_1050` e `arbitrary_windows_certified` permanecem
`false`. Cada campo descreve o estado da prova, sem atribuir falsidade
à conjectura correspondente.

## 1. Custo ponderado de uma faixa

Fixados $L>0$ e $\lambda(L)>0$, conhecemos a constante limite para
$x\|C^*A_L^{-1}C\|$, $x=\log(1/h)$, quando $h\downarrow0$.
O argumento de compacidade não fornece uma função uniforme de $L$
para o início desse regime. A prova quantitativa em $3{,}22\le L\le
3{,}44$ usa um piso efetivamente certificado.

Para o passo não acumulativo $h_0(L)=e^{-48(L+1)^2}$, o que falta é
verificar, a partir da janela antiga,
$$
 J_0 S_h^{-1}J_0^*\prec M,\qquad S_h=A_h-R_{\rm reg},
$$
nas coordenadas de [UNIFORM_EXTENSION, §§2–3](UNIFORM_EXTENSION.md).
A verificação em todos os pontos da cadeia equivale a RH pela fórmula
explícita e inclusão de suportes. Um alvo suficiente, potencialmente
mais forte, é $J_0J_0^*\preceq14(L+1)^2 M$. A construção de Douglas
explica precisamente o majorante necessário para uma solução reduzida
limitada. Ela não disponibiliza gratuitamente essa constante.

**Prioridade matemática.** Estimar o Gram de $V^*\Gamma^{-1/2}C$ em
cada grupo de níveis próximos de 1 do operador compacto $H$, na
métrica $I-H$. É preciso controlar também os cruzados entre grupos
ou somar os custos em uma cota de operador. A parcela regular já custa
até $9(L+1)^2$. A meta alternativa é uma dominação localmente integrável
do traço de borda dividido pela energia, antes de um possível primeiro
zero. A identidade infinitesimal (8) de
[SPECTRAL_OBSTRUCTION](SPECTRAL_OBSTRUCTION.md) não dá o resto em um
passo prescrito. A antiga lei em $t^2$ é impossível para esse passo,
mesmo com um teto polinomial variável. Uma taxa menor de crescimento
para o passo inverso precisa respeitar a condição necessária (3) daquele
texto. Não se usa a amostragem condicional da M195 como premissa.

## 2. Critério aritmético

O [limite ordinário](ARITHMETIC_DEFICIT.md) é conhecido em termos
de $\Delta=\sup_\rho|\Re\rho-1/2|$. A existência de uma única
sequência ilimitada $T_j$ com $\log(1+A(T_j))=o(T_j)$ já implicaria
$\Delta=0$. O mesmo valeria para o supremo do custo de Schur
normalizado $\mathcal N(R)$ no intervalo terminal
$[T_j-\log T_j,T_j]$. Nenhuma dessas estimativas foi demonstrada.
O crivo até 15, as simetrias dos zeros, a certificação de um zero
simples e os limites inferiores lineares não dão um teto assintótico.
A extensão para dois suportes distantes mantém as funções nulas no
intervalo intermediário. As translações desse intervalo teriam de
ser pagas para obter uma janela inteira.

## 3. Obrigações históricas

A prova física de S37 inclui a cabeça de 1050, os cruzados e o restante
infinito. M128 implica M96 com $Q_{600}$ fixo. A reserva de $1/16$
e o controle discreto de GL144 dispensam o traço de S16 no novo
argumento de comparação. Para [S30_BRIDGE, §§6–8](S30_BRIDGE.md)
ainda faltam as seguintes provas.

* Reconstruir e identificar simultaneamente os blocos históricos
  $C,D,G,R$ de K400, a cabeça de 612 coordenadas, os coeficientes
  e os sinais escalares nos respectivos recintos.
* Validar a cobertura espectral de V86 e o teto de S32 para a
  transferência remota.
* Controlar as 2600 direções intermediárias contra a margem específica
  requerida para o transporte integral de K400. O limite físico
  $\mathcal S_{1000}\succeq\mathcal S_{3600}/352$ dá uma comparação
  relativa. As 50 colunas históricas adicionais até 1050 exigem os
  respectivos cruzados.

Nenhuma dessas identificações decorre da boa condição de um teste
em coordenadas harmônicas ou de uma verificação de hashes.
