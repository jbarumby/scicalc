# M176 e M192 · redução da lacuna na janela S37

Os [certificados pares](sector-192-0.json) e [ímpares](sector-192-1.json)
cobrem a mesma forma física e a mesma largura racional da
[M160](../NUMERIA_V186_M160/README.md). Cada setor usa graus
$n=2j+p$, com $p=0$ no par e $p=1$ no ímpar. A cabeça $E_h$ tem
índices $0\le j<h$ e a cauda $Q_J$ começa em $j=J$.

**O maior espaço aprovado é $E_{192}\oplus Q_{193}$ em cada paridade.**
Fica de fora apenas o índice 192, de grau 384 no par e 385 no ímpar.
A aprovação vale para combinações arbitrárias no domínio da forma nesse
espaço. O caso $J=192$ permanece em aberto. A ponte S30 e os indicadores
full_1050, L2, L3 e RH permanecem false.

| Cabeça | Início da cauda | Índices omitidos por setor | Piso físico par | Piso físico ímpar |
|---:|---:|---:|---:|---:|
| 160 | 600 | 440 | 2,7250e-107 | 4,4647e-103 |
| 176 | 600 | 424 | 5,3224e-110 | 8,7203e-106 |
| 192 | 600 | 408 | 4,1581e-112 | 6,8127e-108 |
| 192 | 320 | 128 | 1,0395e-112 | 4,2579e-109 |
| 192 | 212 | 20 | 1,0395e-112 | 4,2579e-109 |
| 192 | 193 | 1 | 1,0395e-112 | 4,2579e-109 |

Os pisos são deslocamentos diádicos verificados por Cholesky e arredondados
para baixo na tabela. Não há pretensão de otimalidade. Usamos o mesmo
deslocamento nos três últimos testes. A última linha também fornece pisos
para $E_{176}\oplus Q_{193}$ por restrição. A primeira linha é uma nova
avaliação de M160. Os pisos e arquivos anteriores continuam independentes.

## Experimentos e limitação

A geometria inicial com 432 colunas de indicadores de largura 1/1050
e corte exterior 12000 chegou aos prefixos 154 e 155 com $J=600$.
Esses ensaios orientaram a escolha de testes de Legendre na região
em que o piso diagonal da cauda é mais fraco. A montagem final usa
832 testes e corte exterior 6000. As mudanças simultâneas não isolam
o ganho de cada parâmetro. Os resultados exploratórios não entram
na prova.

A redução de 408 para um índice foi feita com a cabeça fixa em 192.
A matriz de cálculo ainda cresce ao reter explicitamente a faixa baixa
da cauda. Essa faixa recebe um minorante de sexta ordem e a recuperação
matricial das translações. A montagem exata da cabeça por momentos continua
limitada a 192 modos.

Para a tentativa sem lacuna, cada JSON contém em obstruction um vetor
inteiro de 600 coordenadas, na ordem natural, e um intervalo negativo
para seu quociente de Rayleigh no **minorante** sem deslocamento.
Os valores centrais aproximados são $-3{,}41955\times 10^{-110}$ no par
e $-3{,}01540\times 10^{-106}$ no ímpar.
A direção é obtida fixando a coordenada de índice 192, resolvendo
nas demais coordenadas do ponto médio e arredondando após multiplicar
por $2^{256}$. A verificação usa o vetor inteiro na matriz intervalar
original. A qualidade da resolução central é irrelevante para o sinal
verificado. Portanto esta estimativa não pode aprovar o último índice
simplesmente aumentando a precisão da Cholesky. O sinal da forma física
nesse espaço mais amplo continua indeterminado.

## Reprodução

Em Python 3.12, a partir desta pasta e com um diretório de saída novo,
execute os comandos abaixo.

~~~sh
python -m pip install python-flint==0.9.0
sha256sum -c SHA256SUMS
python -O verify192.py sector-192-*.json
python replay192.py --tests-only
python replay192.py --compare --output ../expansion-results
~~~

Use a opção --parity 0 ou --parity 1 para selecionar um setor.
O lançador fixa o manifesto de M160 no commit 5ecdec5, verifica a cadeia
anterior de insumos até os ZIP da S37 à S44 e trabalha em processos
isolados. O verificador estrutural confere as partições, os orçamentos,
as dimensões e os sinais. A verificação aritmética requer a última linha,
que recalcula os seis espaços e a obstrução e compara os bytes do JSON.
As duas tarefas novas de GitHub Actions executam essa comparação em paralelo.

Os testes comparam a recorrência espacial com quadratura de Gauss,
as linhas com a recorrência M31, as 210 correções com primitivas simples
racionais e o complemento de Schur com uma matriz densa independente.
Um caso de três coordenadas detecta a troca de sinal no bloco baixo
que produziria uma aprovação indevida. Os testes de adulteração cobrem
lacunas, repetições, reserva, débito de erro, direção negativa e escopo.

## Demonstração

### 1. Decomposição e reserva

Usamos a [forma S37 e o domínio de M31](../NUMERIA_V186_M31/PROOF.md).
Sejam $H$ a compressão à cabeça, $A$ a soma das translações físicas,
$c$ a cota de Schur espacial autenticada em 131072 células e
$R=cI-A\succeq0$. A translação de 23 está incluída uma vez.
Separam-se as coordenadas da cauda de índice inicial 192 em

* $u$ no intervalo $[192,600)$,
* $b$ nas bandas $[600,3000)$ e $[3000,6000)$,
* $t$ em $[6000,\infty)$.

Para $z=(u,b,t)$, a forma da cauda é minorada por uma parte diagonal,
a correção de sexta ordem e $\langle z,Rz\rangle$.
A parte diagonal antes das reservas é

$$
d_j=-\tfrac12\log b_n-2b_n-\log(2\pi)-c-\pi_{192}
-\tfrac13\sqrt{b_{384+p}},\qquad
b_n=\frac{4a^2}{(2n-1)(2n+3)}, \quad n=2j+p.
$$

Aqui $a$ é a semilargura racional e $\pi_{192}$ é o débito de polo
da cauda de M31, zero no par. Usamos o
[resolvente de M45](../NUMERIA_V186_M45/PROOF.md) truncado após
seis termos positivos. Retemos a contribuição da borda esquerda em
192 e as ligações internas a cada faixa finita. Removemos as ligações
entre faixas como formas positivas inteiras antes da expansão.

Subtraímos $2s$ de cada diagonal, com $s=2^{-16}$.
Uma parcela $s\|z\|^2$ absorve o resto do cruzado de norma
$\epsilon+\rho$ pelo débito $e=(\epsilon+\rho)^2/s$ na cabeça.
A outra permanece como piso físico da cauda. Os blocos resultantes
são $W_l,W_b$ e $fI$, com $f=d_{6000}-2s$ pela monotonicidade.
Apenas $W_b$ e $fI$ precisam ser positivos nesta etapa. O código
verifica os pisos e pivôs das duas bandas altas. $W_l$ pode ter
diagonal negativa e fica na matriz a testar.

### 2. Cruzado e correção na fronteira

Nos modos de cauda de grau n e de cabeça de grau m o cruzado principal é

$$
V_{nm}=\frac{\sqrt{(2n+1)(2m+1)}}{(n-m)(n+m+1)}
-\langle e_n,Ae_m\rangle+ D_{nm}.
$$

A expansão de ordem 20 da digama tem termos $c_k t^{-2k}$.
Nos modos de cauda, as primitivas de ordem $2k$ e as derivadas anteriores
se anulam nas extremidades. Pela isometria de Fourier, $D$ corresponde
à soma dos $c_k(-I^2)^k$ com a primitiva I de extremo esquerdo zero.
A recorrência da S44 usa as potências completas antes da projeção e
normaliza a coluna racional por $\sqrt{(2n+1)/(2m+1)}$.
Os pares possíveis são $n=2(192+i)+p$ e $m=2(191-l)+p$ com
$i,l\ge0$ e $i+l<20$. O programa confere as 210 posições e inclui
a correção uma vez em $V_l$. Ela não alcança $V_b$ nem o exterior.

Para a norma $\epsilon$ do resto, aplicamos abaixo de 1 a estimativa
de Poisson da S44. Acima de 1 o resto de Binet da S41 é majorado por
$C_0 t^{-42}$. Nos painéis com extremos 1, 100, 170, 206, 230 e 242,
usamos em $[v,w]$ a cota $(C_0 v^{-42})^2$ vezes o majorante do traço
evanescente até w. Vale $242a<384+p$. Para frequências acima de 242,
usamos $(C_0\,242^{-42})^2$ pela isometria. A soma dessas cotas limita
$\epsilon^2$. O polo cruzado de norma $\rho$ entra somente em e.

### 3. Grams exteriores e recuperação

O operador U sintetiza os modos de Legendre de índices $[192,1024)$.
Escreva $Z=RU$, $C=U^*RU$ e $P=AE_{192}$, entendendo $E_{192}$
como síntese da cabeça. Na parte exterior $Z_t=-(AU)_t$. Portanto

$$
A_t=P_t^*P_t,\qquad E=Z_t^*Z_t,\qquad
K=Z_t^*P_t=(AU)_{<6000}^*P_{<6000}-(AU)^*P.
$$

Calculamos $A_t$ e E retirando do Gram total as linhas abaixo de 6000,
incluídas as abaixo de 192. Para Parseval usam-se as translações brutas.
A parte logarítmica exterior tem Gram majorado por L com a estimativa
angular de ordem 20 da S44, a partir do grau $12000+p$.

Para qualquer w, a positividade de R aplicada a $z-Uw$ fornece

$$
\langle z,Rz\rangle \ge
2\Re\langle z,Zw\rangle - w^* Cw.
$$

Se x são as coordenadas da cabeça, completar quadrados nas bandas altas
subtrai $\|V_bx+Z_bw\|^2_{W_b^{-1}}$. O termo exterior a subtrair é
majorado por $\alpha\|P_tx-Z_tw\|^2+\beta x^*Lx$, com
$y=1/64$, $\alpha=(1+y)/f$ e $\beta=(1+1/y)/f$.
Assim a mesma reserva f cobre o termo misto. Não se soma um segundo
débito exterior de M160.

Somamos as duas bandas antes de eliminar w,

$$
\begin{pmatrix}D&X^*\\X&B\end{pmatrix}
=[V_b,Z_b]^* W_b^{-1}[V_b,Z_b],\qquad
M=B+C+\alpha E,\qquad Y=[X-\alpha K,\,-Z_l^*].
$$

A parte em w é $-w^*Mw-2\Re(w^*Y(x,u))$. A positividade de
$C+\alpha E$ e M é verificada por Cholesky. Tomando o supremo em w,
o minorante da forma inteira é $s\|z\|^2$ mais a forma em $(x,u)$ de

$$
N=
\begin{pmatrix}
 H-D-\alpha A_t-\beta L-eI & V_l^* \\
 V_l & W_l
\end{pmatrix}
+ Y^* M^{-1}Y .
$$

Para testar $E_h\oplus Q_J$, mantemos em N os índices $[0,h)$ e
$[J,600)$. Se a restrição é maior ou igual a $\delta I$ com
$0<\delta\le s$, então a forma física nesse espaço tem piso $\delta$.
Esse argumento conserva explicitamente o piso dos modos eliminados.

### 4. Integração e aritmética dirigida

A cabeça de 192 modos usa 2432 bits e a montagem por momentos de S44.
As linhas de translação usam a recorrência demonstrada em
[M160](../NUMERIA_V186_M160/README.md), com 1152 bits para a cabeça
e 3584 para os testes. O programa compara as 36864 posições de cabeça
com a convolução de contato e as 159744 posições comuns entre as linhas
da cabeça e as colunas de teste pela simetria.

O Gram espacial de todas as translações até o índice 1023 usa outra
recorrência. Na coordenada normalizada, para os 26 saltos assinados d
de pesos $w_d$, denote por $Q(n,m)$ a soma de

$$
w_d w_e\int_{L_{de}}^{R_{de}} P_n(x+d)P_m(x+e)\,dx
$$

sobre os pares de saltos d, e. A integração é na interseção de
$[-1,1]$, $[-1-d,1-d]$ e $[-1-e,1-e]$.
Para $n>0$, ponha $F_n=(P_{n+1}-P_{n-1})/(2n+1)$.
A primitiva se anula nos dois extremos. Para $n>m\ge1$ com
$n+m$ ímpar, a integral da derivada de $F_n(x+d)F_m(x+e)$ dá

$$
Q(n,m+1)=Q(n,m-1)+(2m+1)
\left(\frac{Q(n-1,m)-Q(n+1,m)}{2n+1}+2C_n C_m\right),
\quad C_n=\sum_{d<0}w_d F_n(1+d).
$$

Só o extremo superior 1 contribui ao termo de borda superior, pois
nos demais casos uma primitiva se anula. O extremo inferior dobra a
soma por reflexão. Para $Q(0,0)$ somam-se comprimentos ponderados.
Para n par positivo, $Q(n,0)$ vem das bordas de $F_n(x+d)$.
Para n ímpar, $Q(n,1)$ vem das bordas de $F_n(x+d)(x+e)$ mais
$(Q(n-1,0)-Q(n+1,0))/(2n+1)$. A normalização multiplica por
$\sqrt{(2n+1)(2m+1)}/2$. O bloco inicial é confrontado nas 36864
entradas com a quadratura independente de Gauss–Legendre da S43.

As recorrências preservam os raios de Arb ao reduzir para 768 bits.
A verificação final usa 3072 bits. A partir do ponto médio simetrizado
subtraímos da diagonal o limite superior da norma máxima por linha do
erro intervalar. A simetria da matriz exata justifica esse desconto.
Cada teste exige Cholesky em blocos após subtrair também o deslocamento
diádico indicado no certificado. Nenhum piso histórico serve de hipótese.
