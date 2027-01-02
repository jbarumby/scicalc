# Uma redução finita ponderada e o passo local

A cota de [WEIGHTED_RESOLVENT](WEIGHTED_RESOLVENT.md) para o operador
inteiro e a fórmula para a projeção baixa em
[SPECTRAL_OBSTRUCTION](SPECTRAL_OBSTRUCTION.md) descrevem escalas
diferentes. No limite a largura antiga fixa o custo total é da ordem
de $1/x$ para $x=\log(1/h)$. A parcela de uma banda espectral fixa
abaixo de 1, incluindo 1, é $h x$ vezes o traço ponderado da equação
(8) daquele documento, a menos de $o(hx)$. O traço pode crescer muito
quando a largura varia. Não se troca aqui a ordem dos limites.

## 1. Novo teorema local sem piso de entrada prescrito

Seja $\lambda(L)$ o fundo do operador físico com **as duas paridades**.
Para $3{,}22\le L\le L'\le3{,}45$ temos
$$
 \boxed{\lambda(L')\ge
   \min(\lambda(L),2^{-8})-7800(L'-L).} \tag{1}
$$
A constante da M195 era 16384 em $[3{,}22,3{,}39]$.

De fato, tome $L'=L+h$, $x=\log(1/h)\ge2^{24}$,
$\ell=\min(\lambda(L),2^{-8})$, $\nu=\ell-7800h$.
O operador antigo deslocado $A=A_L-\nu I$ tem piso $7800h$
por definição, mesmo se $\ell$ for negativo. Use o majorante
(7) de WEIGHTED_RESOLVENT e o resíduo localizado (6). Então
$$
 \|C^* A^{-1}C\|\le \frac{10}x+
 \frac{(88\sqrt{1+x}+1200)^2}{7800}<x-8.
$$
Para a última desigualdade, o quociente
$(88\sqrt{1+x}+1200)^2/(x-8-10/x)$ decresce nessa faixa, dividindo
numerador e denominador por $x$. A verificação em $2^{24}$ é dirigida.
A faixa nova deslocada tem piso pelo menos $x-7-\mu>x-8$, por
[SYMBOL, §3](../NUMERIA_V186_M194/SYMBOL.md) e $\mu=2^{-8}$.
Minimizar no bloco antigo deixa assim um Schur positivo na faixa nova,
o que prova $\lambda(L+h)\ge\nu$. Não houve hipótese de sinal na união.

A desigualdade vale também truncando o novo fundo em $2^{-8}$.
Qualquer intervalo de larguras considerado admite subdivisão **finita**
com passos no máximo $e^{-2^{24}}$. A soma telescópica dá (1).
Não se pede uma montagem matricial em cada um desses pontos.
O fundo truncado é não crescente por inclusão e portanto Lipschitz.

Dado $A_L\succeq 2^{-S}I$, $S\ge8$, é permitido acrescentar até
$2^{-S}/31200$ à semilargura, respeitado $L'\le3{,}45$, conservando
$2^{-S-1}$. O passo diádico usado nos registros é $2^{-S-15}$.
Em particular a prova da M195 em $a=1{,}69$ já basta para
$1{,}69+2^{-551}$ com piso $2^{-537}$.
Repetir o procedimento com pisos sucessivamente menores pode esgotar
a margem a uma largura finita. Esta cautela também se aplica a
qualquer regra de passo definida exclusivamente pelo piso declarado.

## 2. Seleção dos canais que exigem uma inversa

Damos uma redução para **todo** $L\ge3{,}30$ com o operador antigo
de piso positivo. Ponha $d=L+1$, $h_0=e^{-48d^2}$ e $0<h\le h_0$.
A estimativa $\|C\|\le3d$ é incondicional, por disjunção das saídas
aritméticas, a desigualdade de Carleman e
$\sum_{q\le n}\Lambda(q)^2/q\le2\log^2 n$.
A demonstração está em [M195, §2](../NUMERIA_V186_M195/UNIFORM_EXTENSION.md).
Os contatos que entram só na união integram $C$, assim como os
contatos parciais. Nas diagonais usam-se as translações internas.
Não se precisa de continuidade na norma das translações.

Agora use a decomposição $A_L=\Gamma-K$ de WEIGHTED_RESOLVENT, §3,
com $\mu=\nu=0$, $B=L+1$ e um corte $a_0\le1/2$ **escolhido pela largura**.
Escolha o primeiro $a_0=2^{-j}$, $j\ge1$, para o qual
$$
 \alpha_0+1+2\operatorname{atanh}(e^{-a_0/2})+
 2\arctan(e^{-a_0/2})>2+2\sum_{0<\log q\le B}\frac{\Lambda(q)}{\sqrt q}.
$$
O lado esquerdo tende a infinito. Em cada compacto os índices necessários
são limitados. Aqui $\Gamma\succeq 2I$ sem hipótese sobre $\lambda(L)$.
$K$ tem núcleo limitado, logo é Hilbert–Schmidt. Defina
$$
 H=\Gamma^{-1/2}K\Gamma^{-1/2},\qquad
 P=\mathbf1_{(1/2,\infty)}(H),\qquad Y=\Gamma^{-1/2} C .
$$
O posto de $P$ é no máximo $4\|H\|_{\rm HS}^2\le\|K\|_{\rm HS}^2
\le L[4(B+\sinh B)+1/a_0]$, quantidade limitada em compactos.
A forma em coordenadas $z=\Gamma^{1/2}f$ é
$\langle z,(I-H)z\rangle$, com $z$ variando em todo $H_L$.
A positividade com piso do operador antigo implica $I-H\succ0$ com
piso, pela compacidade de $H$ e ausência de núcleo.
Seja $V$ uma isometria sobre o espaço finito $P H_L$. Em suas
coordenadas ponha
$$
 M=V^*(I-H)V,\qquad J_0=V^*Y,\qquad R=J_0^*M^{-1}J_0 .
$$
Temos a identidade e o majorante
$$
 C^* A_L^{-1} C
 =\underbrace{Y^*(I-P)(I-H)^{-1}(I-P)Y}_{R_{\rm reg}}+R,
 \qquad 0\preceq R_{\rm reg}\preceq C^*C\preceq9d^2 I. \tag{2}
$$
O fator 2 da inversa no complemento é pago por $\Gamma\succeq2I$.
Já a parte finita é exatamente a soma de Grams
$$
 R=\sum_{\eta_j>1/2}
 \frac{(C^*\Gamma^{-1/2}v_j)\otimes(C^*\Gamma^{-1/2}v_j)}{1-\eta_j}
$$
nos autovetores ortonormais de $H$. O símbolo $w\otimes w$ designa
$g\mapsto w\langle w,g\rangle$. A contribuição de um canal ortogonal à
imagem de $Y$ é zero, por menor que seja $1-\eta_j$.
Todas essas igualdades admitem o espaço finito vazio.

### Identificação com o $J_0$ variacional da M195

Como $v_j=\eta_j^{-1}\Gamma^{-1/2}K\Gamma^{-1/2}v_j$,
as colunas de $V$ pertencem a $\operatorname{Dom}\Gamma^{1/2}$.
Tome $Z=(\Gamma^{1/2}V)^*\Gamma^{1/2}V$,
$U=\Gamma^{1/2}V Z^{-1/2}$ e $F=\Gamma^{-1/2}V Z^{1/2}$.
Assim $U^*U=U^*F=I$ e as colunas de $F$ pertencem a
$\operatorname{Dom}\Gamma=\operatorname{Dom}A_L$.
Também $U$ está no domínio de forma. De fato cada coluna de
$\Gamma^{1/2}V$ é combinação de saídas de $K$, cujo núcleo em
$[-B,B]$ é de variação limitada. A convolução de tal núcleo com
uma função de suporte limitado em $L^2$ é limitada e de variação
limitada em $[0,L]$, mesmo após o corte. Isso basta pelo critério
de saltos. Logo $Q=I-UU^*$ preserva o domínio de forma e
$QA_LF=0$, pois $A_LF=\Gamma^{1/2}V M Z^{1/2}$.
Com a diagonal exata em $Q$, a fórmula de
[Douglas, §2](DOUGLAS_FACTORIZATION.md) resulta em
$(Z^{1/2}MZ^{1/2},Z^{1/2}J_0)$.
Essa congruência preserva exatamente $R$.
Trata-se de uma escolha específica de levantamento físico de dimensão
finita. Não se atribui o mesmo majorante automaticamente a uma redução
que troque a cauda por um minorante arbitrário.

## 3. Uma hipótese localizada suficiente, sem acumulação

Na fórmula (2), defina a forma
$S_h=A_h-R_{\rm reg}$. Seu piso é ao menos
$39d^2-7>0$. Com $h=h_0$, basta demonstrar
$$
 \boxed{\quad J_0 S_h^{-1}J_0^* \prec M. \quad} \tag{3}
$$
No posto zero a condição é vazia. A desigualdade é matricial,
incluindo todas as correlações entre canais. É equivalente a
$\theta=\|S_h^{-1/2}R S_h^{-1/2}\|<1$ pela igualdade das normas
dos produtos nas duas ordens, ou pela fatoração de Douglas.
O Schur restante é $\succeq(1-\theta)S_h$.
O cisalhamento $(f,g)\mapsto(f+A_L^{-1}Cg,g)$ e sua inversa
são limitados e preservam os domínios de forma. Um piso explícito
na união é, por exemplo,
$$
 \frac{\min(\lambda(L),(1-\theta)(39d^2-7))}
 {(1+\|A_L^{-1}C\|)^2}.
$$
Esse último piso atesta a existência de uma reserva após o teste.
Ele não define o passo nem entra em (3). Com a cauda exata, (3)
também é necessária para positividade estrita da união.
Usar a própria positividade da união para verificá-la seria circular.

Uma condição suficiente mais simples, ainda aberta, é
$$
 J_0J_0^*\preceq14d^2 M. \tag{4}
$$
Ela só envolve o intervalo antigo, o cruzado e os canais selecionados.
O custo total seria $\le23d^2$. Absorvê-lo com metade da energia
antiga deixa $2d^2-7>1$ na faixa nova. Um piso antigo $\delta\le1$
daria $\delta/2$ na união. A condição ponderada W da M195 implicaria
(4), pois limitaria o custo total por $(4+9)d^2$.
Não se exige de todos os autovalores uma lei com expoente maior que
um em relação à sua energia. A estimativa (2) de WEIGHTED_RESOLVENT
já verifica (4) nas larguras certificadas dentro de seu intervalo.

Partindo da M195 ou de uma janela completa da M196, defina
$L_{j+1}=L_j+\exp(-48(L_j+1)^2)$. Se a sequência fosse limitada
por $B_*$, todos os passos seriam pelo menos $e^{-48(B_*+1)^2}$.
Logo diverge. As constantes de construção, o custo regular e a dimensão
necessária são limitados em cada compacto. Mesmo que a margem em
(3) varie, até uma largura finita são necessárias somente **finitas**
reservas positivas. Nenhuma variação do sinal de um contato interrompe
a regra de construção. A questão restante é provar (3) ou um controle
suficiente como (4) em cada ponto de partida positivo da cadeia.
Pela inclusão de suportes e a fórmula explícita da M194, a validade
de (3) ao longo de toda a cadeia a partir da base é equivalente a RH.
O argumento acima não a assume.

## 4. Escala do passo

O teste anterior de projeções com $t^2$ não se sustenta no passo
original. [SPECTRAL_OBSTRUCTION](SPECTRAL_OBSTRUCTION.md) dá um
limite quantitativo mais forte e identifica o traço do fundo que
precisa ser controlado. Encurtar para
$\min(h_0,\exp(-K e^{\alpha L}))$ com $\alpha>\beta_*$ e algum $K$
elimina a contradição de escalas. A prova de
[amostragem da M195](../NUMERIA_V186_M195/SAMPLING_REFINEMENT.md)
obtém a condição forte nesse regime **sob RH**. Não fornece a prova
incondicional de (3). O resultado (1) e a extensão sobre suportes
desconexos em [ARITHMETIC_DEFICIT](ARITHMETIC_DEFICIT.md) preservam
seus alcances finitos ou restritos.
