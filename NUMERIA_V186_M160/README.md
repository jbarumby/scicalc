# M144 e M160 · absorção matricial com resolvente de sexta ordem

Os quatro certificados dão pisos positivos para a forma física S37 em
$E_h\oplus Q_{600}$, separadamente em cada paridade. A cabeça usa os índices
$j<h$, com graus $n=2j+p$. A cauda contém todos os índices a partir de 600.
A faixa $h\le j<600$ permanece excluída. **L2, L3 e RH continuam false.**

| Montagem | Prefixo avaliado | Piso físico par | Piso físico ímpar |
|---|---:|---:|---:|
| 288 colunas | 128 | 5,9074e-101 | 2,5604e-97 |
| 288 colunas | 144 | 2,7208e-105 | 2,7711e-102 |
| 432 colunas | 144 | 3,8697e-105 | 3,5558e-102 |
| 432 colunas | 160 | 5,5770e-109 | 9,5316e-105 |

A tabela arredonda para baixo. Os JSON guardam os limites diádicos.
Uma aprovação em h também vale por restrição para todo prefixo menor
da mesma paridade, com a mesma cauda. Cada execução testa explicitamente
a dimensão anterior e o novo alvo. As duas montagens partilham uma cabeça
de 160 modos. M144 usa somente a restrição correspondente. A concordância
entre os testes na dimensão comum não exige igualdade dos pisos, pois o
majorante muda.

## Como reproduzir

Em Python 3.12, a partir desta pasta, use os comandos abaixo.
O último refaz a aritmética e compara os JSON completos. Escolha um
diretório de saída novo.

~~~sh
python -m pip install python-flint==0.9.0
sha256sum -c SHA256SUMS
python -O checks.py sector-*.json
python run.py --tests-only
python run.py --compare --output ../hybrid-results
~~~

Para executar apenas o primeiro estágio, acrescente a opção
--through 144. A opção --parity 0 ou --parity 1 seleciona o setor.
O lançador autentica o manifesto da pasta M104 no commit a5cc13f,
as dependências M31, M45 e M53 e os arquivos de entrada S37 a S44.
Cada paridade roda em processo próprio. A CI registra o resultado em
um artefato por paridade. O verificador estrutural confere os sinais,
a partição, os blocos e a reserva exterior. A garantia aritmética requer
a regeneração.

A [reprodução histórica da R5](../NUMERIA_V186_M104/r5_ci/README.md)
continua separada, a 2048 bits e com os seis módulos históricos fixados.
A R5 usa 64 colunas e resolvente de quarta ordem. A extensão aqui
combina a montagem assinada corrigida e a absorção anisotrópica da R5
com os blocos de sexta ordem e as caixas de suportes transladados
sobrepostos de [M128](../NUMERIA_V186_M104/README.md).

## Escolha dos parâmetros

| Alvo | Cortes em índices j | Centros | Intervalos por lado | Largura |
|---|---|---:|---:|---:|
| M144 | 600, 3600, 8000 | 12 | 12 | 1/640 |
| M160 | 600, 3600, 8000, 12000 | 12 | 18 | 1/850 |

No ensaio inicial com a geometria M144, a busca numérica de positividade
até a dimensão 160 chegou a 158 no par e 155 no ímpar para as frações
1/2 e 3/4. Com 7/8, chegou apenas a 131 e 116. Esses números orientaram
a escolha e não são usados como certificados. Ampliamos conjuntamente
o número de colunas, o suporte e a faixa finita e mantivemos 3/4.
A comparação não isola o ganho de cada alteração. Nenhum piso anterior
entra como hipótese ou como parcela do novo cálculo.

## Justificativa matemática

### Translações e cabeça

Mantemos a largura racional, os treze deslocamentos e as normalizações
de [M31](../NUMERIA_V186_M31/PROOF.md). Para o deslocamento positivo
$y=\log(q)/a$ na coordenada normalizada, escreva

$$
Q(n,m)=\int_{y-1}^1 P_n(x)P_m(x-y)\,dx .
$$

O código soma esses valores com os pesos $\log(r)/\sqrt q$.
Para $n>0$, a primitiva $F_n=(P_{n+1}-P_{n-1})/(2n+1)$ anula-se
nas extremidades. Tome $F_0=x+1$. Integrar a derivada do produto
$F_n(x)F_m(x-y)$ dá, para $n>m\ge1$,

$$
Q(n,m+1)=Q(n,m-1)+\frac{2m+1}{2n+1}
\big(Q(n-1,m)-Q(n+1,m)\big).
$$

Quando $m=0$, substitui-se $Q(n,m-1)$ por $-Q(n,0)$.
A semente é a integral de $P_n$ desde $y-1$ até 1.
A reflexão $x\mapsto y-x$ dá $Q(n,m)=(-1)^{n+m}Q(m,n)$.
Com a mesma paridade, as duas orientações do salto têm o mesmo valor
e o fator total é $\sqrt{(2n+1)(2m+1)}$.
A recorrência é linear com coeficientes independentes de y, o que
permite somar as sementes antes de iterar. As 25.600 entradas da
cabeça são confrontadas com a montagem independente por convolução.
Os testes também comparam fatias com a recorrência original da M31.
A integração espacial usa Gauss–Legendre de ordem 319 ou 320,
exata para os polinômios de grau máximo 636 ou 638. Para o termo
misto das potências inversas vale $319+40<1200$ e o código testa
explicitamente o anulamento.

### Blocos finitos e resíduo

Aplicamos a [prova de M45](../NUMERIA_V186_M45/PROOF.md) com seis
termos. Retêm-se apenas as ligações internas a cada banda semiaberta
e a contribuição da extremidade esquerda em 600. A exclusão de uma
ligação inteira remove uma forma positiva antes da expansão do
resolvente. O resto da expansão é positivo por cálculo funcional.
Isso dá os minorantes em banda $W_i$ e o piso f além do último corte F.

Se $P_i$ são as linhas de translação, o cruzamento finito usa

$$
(V_i)_{jm}=\frac{\sqrt{(2n+1)(2m+1)}}{(n-m)(n+m+1)}-(P_i)_{jm},
\quad n=2j+p.
$$

Antes de passar a essas linhas assinadas, o código acumula $P_i^*P_i$
para Parseval. Do Gram espacial total retiram-se as linhas $0\le j<600$
e cada banda finita exatamente uma vez. O restante $A_t$ começa em F.
A cota angular $L_t$ também começa em F, grau $2F+p$.

### Absorção e débito

Para as indicadoras normalizadas U com reflexão de paridade,
a separação dos suportes originais dá $U^*U=I$.
Se $R=cI-A\succeq0$ é a parte recuperada das translações e
$Z=RU$, a métrica é $C=U^*RU$.
O cálculo por interseções de intervalos inclui todos os termos cruzados,
usando $C=(F(c+1)-F(c)-I)/2$ com $F(s)=U^*(sI-A)^2U$.
Neste parágrafo $F(s)$ representa uma função matricial, distinta do corte.
O Gram exterior E de Z é $F(c)$ menos todas as linhas anteriores ao corte.

A positividade de R aplicada a $z-Uw$ e o quadrado completo da reserva
$\lambda\|v\|^2$ na componente exterior de $z=(u,v)$ dão

$$
\langle z,Rz\rangle+\lambda\|v\|^2
\ge 2\Re\langle w,Z_b^*u\rangle-w^*Tw,\qquad
T=C+E/\lambda,\qquad\lambda=3f/4.
$$

O supremo em w fornece $Z_b T^{-1}Z_b^*$. Somamos os Grams antes
da única inversão auxiliar,

$$
\begin{pmatrix}D&X^*\\X&B\end{pmatrix}
=\sum_i [V_i,Z_i]^*W_i^{-1}[V_i,Z_i],
\qquad G_b=D-X^*(B+T)^{-1}X.
$$

O algoritmo verifica os pivôs de cada banda e a positividade de T e B+T.
Com $y=2^{-6}$ e $\nu=2^{-32}$, o débito é

$$
G=(1+\nu)\left[G_b+
\frac{(1+y)A_t+(1+1/y)L_t}{f-\lambda}\right]
+(1+1/\nu)\frac{(\epsilon+\rho)^2}{d}I .
$$

Somente a cauda exterior consome $f-\lambda$. Os erros de digama e
do polo cruzado entram uma vez com o piso global $d$ da cauda.
As bandas incorporadas não recebem um segundo débito por Young.
O teste de inversão densa cobre duas bandas com métrica não diagonal
e uma reserva exterior.

### Aritmética de intervalos

A cabeça usa 1920 bits. Seu registro intermediário conserva ponto médio
e raio diádicos, verificando inclusão na reconstrução. As primitivas das
translações e caixas usam 1152 bits. Os Grams, o resolvente e o débito
usam 768 bits, sempre com aritmética de bolas. Em 3072 bits subtraímos
do ponto médio simetrizado do minorante a norma máxima por linha do
erro intervalar e aplicamos Cholesky por blocos. Assim
$H_h-G_h\succeq\delta I$ para cada teste aprovado. Pelo quadrado
completo de M53, o piso físico é limitado inferiormente por

$$
\frac{\min(\delta,d)}{(1+\sqrt{\|G_h\|_\infty/d})^2}.
$$

Os arquivos registram a reserva, os pisos, os traços dos Grams e os
pivôs. Os testes de adulteração rejeitam sobreposição, lacuna, fração
alterada, falta de prefixo e promoção indevida de indicadores globais.
