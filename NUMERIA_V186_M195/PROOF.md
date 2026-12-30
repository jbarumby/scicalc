# M195 · A forma física através do contato de 29

Para $p=0$ (par) e $p=1$ (ímpar), a energia física satisfaz
$W_a[f]\ge\delta_p\|f\|^2$ em todo o domínio de forma, com os
pisos abaixo. As potências de dois designam **minorantes**.

| Semilargura $a$ | $\delta_0$ | $\delta_1$ | Justificativa |
|---|---:|---:|---|
| $0<a\le 42/25$ | $2^{-484}$ | $2^{-472}$ | §5 e inclusão |
| $42/25<a\le169/100$ | $2^{-536}$ | $2^{-472}$ | §§5–6 e inclusão |
| $169/100<a\le169/100+2^{-552}$ | $2^{-537}$ | $2^{-537}$ | §7 |

Não substituímos os pisos mais fortes já obtidos em subintervalos.
Os resultados desta página são incondicionais, no sentido de que não
requerem hipótese sobre os zeros ou sobre as matrizes históricas.

## 1. Base, operador e domínio

A referência é [M194](../NUMERIA_V186_M194) no commit
`f5a53e0bf40bbab05e08a3296c5ba2500b86f52c`.
O SHA-256 do manifesto com 31 arquivos é
`3abd5cb14d8631afea2b7411e0b61ded6f9288fbc1a8a24faeff2fbd0349482e`.
[replay195.py](replay195.py) fixa esse valor e revalida a cadeia
M193, M192R1, M192, M160 e anteriores. A auditoria dos oito setores
e dos três registros agregados da M194 reproduziu os bytes de referência.
A montagem estendida também foi executada com a reprodução histórica
no [GitHub Actions](https://github.com/jbarumby/scicalc/actions/runs/52612393491).

* Em [PROOF](../NUMERIA_V186_M194/PROOF.md) e
  [RESULTS](../NUMERIA_V186_M194/RESULTS.json), a semilargura $81/50$ tem
  pisos $2^{-448},2^{-436}$. Em $33/20$ só o par de arquivos
  `wide` dá os pisos completos $2^{-484},2^{-472}$.
  Os demais registros daquela largura provam apenas restrições.
* [SYMBOL](../NUMERIA_V186_M194/SYMBOL.md) fornece a representação
  por saltos e o cruzado limitado. [SEMIGROUP](../NUMERIA_V186_M194/SEMIGROUP.md)
  dá um passo local até $33/20+2^{-587}$ com piso $2^{-485}$.
  Reexaminamos a regularização e o domínio em [RESOLVENT](RESOLVENT.md).
* [EXTENSION](../NUMERIA_V186_M194/EXTENSION.md) usa a fórmula explícita
  com pares de zeros conjugados fora da reta crítica. A taxa de §4 é
  auditada em [ARITHMETIC_DEFICIT](ARITHMETIC_DEFICIT.md). Não se usa
  a taxa nula para obter os pisos. A avaliação do controle espectral
  de SYMBOL, §6, está em [UNIFORM_EXTENSION](UNIFORM_EXTENSION.md).

Mais precisamente, em $[-a,a]$ estenda $f$ por zero e ponha
$F(t)=\int f(x)e^{itx}dx$. Sobre $L^2$ complexo exija
$\int\log(2+|t|)|F(t)|^2dt<\infty$. Para $q=r^k$ com $r$ primo, $k\ge1$,
$$
\begin{aligned}
(\mathcal A f)(x)&=\sum_{\log q<2a}\frac{\log r}{\sqrt q}
 \big(f(x+\log q)+f(x-\log q)\big),\\
W_a[f]&=\int_{\mathbb R}(\Re\psi(1/4+it/2)-\log\pi)
          |F(t)|^2\frac{dt}{2\pi}-\langle f,\mathcal Af\rangle\\
 &\quad+\iint2\cosh((x-y)/2)\overline{f(x)}f(y)\,dy\,dx.
\end{aligned}
$$
A forma é fechada e limitada inferiormente. As perturbações são
limitadas em cada janela. A realização autoadjunta e o domínio de
operador estão descritos em RESOLVENT, §1. A reflexão comuta com a
forma. O polo em cada setor vale $2(-1)^p|\langle e^{x/2},f\rangle|^2$.
Usamos a síntese ortonormal
$\sqrt{(2m+1)/(2a)}P_m(x/a)$ de grau $m=2i+p$ para $i\ge0$.
Uma janela menor se inclui isometricamente por zero. Os deslocamentos
extras têm autocorrelação nula, inclusive na igualdade de contato.
A transformada e o polo são conservados. Isto transporta um piso de
setor inteiro, independentemente da base, às semilarguras menores.

## 2. Contato e parâmetros físicos

[contact195.py](contact195.py) compara uma enumeração por bases primas
a uma lista explícita. Arb dá
$$
 \log27<84/25<\log29<169/50<\log31,\qquad
 1{,}6836479149932369<\tfrac12\log29<1{,}6836479149932371 .
$$
Os comprimentos assinados $2a-\log29$ são aproximadamente
$-0{,}00729582998647$ e $0{,}01270417001353$.
O peso é $w=\log29/\sqrt{29}\simeq0{,}625291137891515$ por sentido.
Escrevendo $d=\log29/a$ e $l=(2-d)_+$, as duas contribuições a
$-\mathcal A$ sobre o primeiro modo de cada setor somam, por setor,
$-wl$ e $wl(3d^2-l^2)/4$. Basta integrar o produto das constantes
ou o produto dos dois polinômios lineares normalizados na interseção
e usar a reflexão. Em $1{,}68$ ambas são zero. Em $1{,}69$ são cerca de
$-0{,}004700476286$ e $+0{,}013995557557$. Os controles de 27, 29 e 31
não são somados de novo à forma.

A cabeça $[0,H)$ tem $H=256$ índices por paridade. A compressão física
completa usa 5312 termos de momentos refletidos de S44 a 3136 bits,
com $3a/2<\pi$. Para os produtos de grau até $4(H-1)+2p$ em cada
peça, a ordem $2H-1+p$ de Gauss–Legendre é suficiente. As primitivas
espaciais ampliadas usam grau máximo $4(H+R-1)+2p$ para $R$ testes
de translação. Conferimos as linhas comuns pelos dois métodos. Os
[testes](tests/test195.py) incluem também integrações em monômios
independentes da recorrência. O majorante $\|\mathcal A\|\le c_0$
segue de [M193, §4](../NUMERIA_V186_M193/PROOF.md) com os novos saltos.
A varredura inteira usa 262144 células, pesos positivos, coeficientes
majorados em unidades de $2^{-48}$ e ordenação dirigida dos saltos.
Os racionais completos constam de `head.cap`.

| $a$ | Sentidos | Peças | $c_0$ menor que | Último painel de comparação | Corte $n$ | Piso em $n$ maior que | Piso exterior maior que |
|---|---:|---:|---:|---:|---:|---:|---:|
| $42/25$ | 30 | 31 | 5,419038 | 304 | 1344 | 0,12103 | 1,61699 |
| $169/100$ | 32 | 33 | 5,490069 | 302 | 1472 | 0,13501 | 1,54002 |

O painel 309 da M194 viola $309a<512$. Tomamos o maior inteiro
abaixo de $512/a$ para a comparação. O piso escalar do §3 no corte
1088 da M194 cai entre $-0{,}091$ e $-0{,}089$ na primeira largura
e entre $-0{,}168$ e $-0{,}166$ na segunda. Seria inválida uma
eliminação usando esse piso como denominador positivo.
[geometry195.py](geometry195.py) confere a primeira escolha na malha
de passo 64 a partir de 1088 que supera $3/25$, próxima à margem
antiga. A diagonal é crescente e o ponto anterior falha em ambos os
setores. O sinal desse teste escalar não decide o sinal da forma.

## 3. Contabilidade da cauda até infinito

Fixemos $x$ na cabeça e $z=(u,d,o)$ na cauda ortogonal $Q_H$. Usamos
$u$ em $[H,n)$, $d$ em $[n,3000)$ e $[3000,6000)$ e $o$ em
$[6000,\infty)$. Todos os índices são índices de paridade. Seguimos a
[auditoria de domínio da M193](../NUMERIA_V186_M193/AUDIT.md) e os
[§§3–4 da M194](../NUMERIA_V186_M194/PROOF.md) com estas substituições.

Ponha $b_m=4a^2/((2m-1)(2m+3))$ e
$P_i^2=\prod_{j=0}^{i-1} b_{2H+p-j}$. As 66 primitivas sucessivas
têm normas limitadas por $P_i$ e extremos nulos, pois o grau
mínimo antes de cada integração ainda é positivo. A norma do resto
depois de $t^{-40}$ na imagem da cauda é limitada por
$$
 \epsilon=\sum_{j=21}^{32}|c_j|P_{2j}+C_{32}P_{66},\qquad
 c_j=(-1)^{j+1}4^j B_{2j}(1/4)/(2j).
$$
O majorante pontual de Binet de M194 é válido para todo $t>0$.
A integração de $u^{2j-1}/(e^{2\pi u}-1)$ na semirreta real dá
$\Gamma(2j)\zeta(2j)/(2\pi)^{2j}=|B_{2j}|/(4j)$ pela série geométrica,
Tonelli e a identidade de Euler. [analysis195.py](analysis195.py)
recalcula os 34 momentos, com a auditoria da eta de M192R1. A recorrência
racional de M194 verifica os coeficientes e $C_{32}$. Não se transfere
a integral real a um contorno complexo. O erro é menor que
$5{,}108\cdot10^{-88}$ e $6{,}554\cdot10^{-88}$, respectivamente,
em ambas as paridades. A estimativa por painéis, mais de $10^{12}$
vezes maior, serve só de comparação. As 20 potências efetivas
afetam os 210 pares de fronteira $i=H+j$, $i'=H-1-l$ com
$j,l\ge0$ e $j+l<20$. Os sinais são verificados em cálculo separado.

Com $\pi_H$ o débito de polo na cauda (zero no par), $\rho$ o
controle misto de polo, $s=2^{-30}$ e
$\tau=\epsilon+\sum_{j=1}^{20}|c_j|P_j^2$, a diagonal disponível é
$$
 d_i=-\tfrac12\log b_{2i+p}-\log(2\pi)-c_0-\pi_H-\tau-2s .
$$
Uma reserva $s$ paga o cruzado omitido com custo
$e=(\epsilon+\rho)^2/s$ na cabeça. A outra fica explícita.
À diagonal somamos nas três faixas finitas a correção de resolvente
$Z_6$ da [M192R1, §3](../NUMERIA_V186_M192R1/PROOF.md).
As ligações entre faixas são descartadas como quadrados positivos
antes da expansão. Para $D=\operatorname{diag}(b_{2i+p})$ e o
multiplicador logarítmico $\Lambda=\log(|t|/(2\pi))$ transportado
pela isometria de Fourier, as formas residuais distintas são
$$
 R_0=c_0 I-\mathcal A_{QQ},\qquad
 S=\Lambda_{QQ}+\tfrac12\log D+\log(2\pi) I-Z_6 .
$$
Usam-se as minorantes tangentes de $R_0[z-Uw]\ge0$, $S[z-Ft]\ge0$,
com as primeiras $R,k$ colunas de cauda, respectivamente. Os
parâmetros $t,w$ são livres. As colunas podem ter suporte comum.

Em $v=(x,u)$, com $Bv=(t,w)$ e $Jv=(x,t,w)$, a primeira redução é
$$
 N_B[v]=W_{HH}[x]+2\Re\langle u,Vx\rangle+W_l[u]
 +2\Re\langle u,[S_l,Z_l]Bv\rangle-G[Jv].
$$
Aqui $V$ contém o cruzado logarítmico menos as translações mais
a correção de fronteira, $W_l$ a diagonal com $Z_6$, e $S_l,Z_l$
as linhas baixas das duas tangentes na ordem log, translação.
O custo $G$ soma os seguintes termos, conforme
[M193, §2](../NUMERIA_V186_M193/PROOF.md).

1. Dois Grams conjuntos obtidos ao minimizar em $d$, com LDL dirigida
   e pivôs positivos em cada banda.
2. $e\|x\|^2+S[Ft]+R_0[Uw]$.
3. Com $f=d_{6000}>0$ minorado para fora, o único débito do exterior é
   $((1+y)Z+(1+1/y)L_o)/f$, $y=1/128$. Aqui $Z$ é o Gram de
   translações $x^*A_o x-2\Re w^*K_o x+w^*E_o w$ obtido por Parseval.
   $L_o$ é o majorante logarítmico conjunto em $(x,t)$ de ordem
   angular 20 com parâmetro interno $1/64$. A desigualdade de Young
   foi aplicada ao quadrado da soma antes da divisão por $f$.

A solução aproximada para $B$ é convertida em um mapa diádico exato.
[produce195.py](produce195.py) avalia $J^*GJ$ e os dois termos
lineares nas bolas originais. Não é necessária nenhuma cota para a
inversa da métrica usada na escolha. [powers.py](../NUMERIA_V186_M193/powers.py)
recupera a tangente da diferença positiva entre a perda uniforme de
potências e a efetiva, usando a projeção em $[H,n-20)$. Cada potência
alcança no máximo 20 índices, logo nenhuma linha alcança $d$.
Troca-se a reserva por $s'=2^{-49}$, devolvendo $2(s-s')I$ na faixa
baixa e pagando na cabeça somente
$(\epsilon+\rho)^2(1/s'-1/s)I$. Nas bandas e exterior se descarta a
folga. A matriz corrigida $N$ satisfaz, em todo o domínio,
$$
 \boxed{W_a[x+z]\ge N[v]+s'\|z\|^2.} \tag{1}
$$

## 4. Cholesky, Schur e resíduo variacional

Na ordem inversa dos índices, a Cholesky central em blocos de até 24
propõe um fator diádico. Retornando as linhas à ordem original,
o programa calcula nas bolas da matriz completa
$$
 \eta=\max_i\sum_j\sup |(N-D_0D_0^*-2\delta I)_{ij}|.
$$
Por simetria o erro em norma é no máximo $\eta$. Se $\eta<\delta$,
então $N\succeq\delta I$ e, por (1) e $\delta<s'$, temos o piso físico
$\delta$ inclusive quando $v=0$. Os hashes de $D_0$ e $B$ fixam os
pontos usados na reprodução. Quando o teste falha, só um quociente de
Rayleigh com extremo superior negativo na matriz **sem deslocamento**
certifica obstrução. Caso contrário reduzimos o deslocamento e subimos
a precisão. Nos casos negativos, refazemos a prova de Gram sobre
$[i+1,n)$, sendo $i$ o índice isolado no setor.

Para os setores completos isole $i=0$. No outro caso fixe em zero
os índices menores que $i$. Escreva a compressão de $N$ sobre $[i,n)$
como $\left(\begin{smallmatrix}c&b^*\\ b&A\end{smallmatrix}\right)$.
A prova de Gram no espaço inteiro ou no complemento implica
$A\succeq\ell I$ com $\ell=\delta>0$. Com um ponto diádico $\xi$
proposto a 1024 bits e $r=b-A\xi$, expandir $r^*A^{-1}r$ dá
$$
 b^*A^{-1}b=2\Re(b^*\xi)-\xi^*A\xi+r^*A^{-1}r .
$$
Portanto, com $q=c-2\Re(b^*\xi)+\xi^*A\xi$,
$$
 q-\|r\|^2/\ell\le \sigma_i=c-b^*A^{-1}b\le q.
$$
São recintos do Schur da **matriz minorante**. Os extremos do custo
de resíduo vêm de Arb. É possível usar o majorante ponderado
$r^*(\ell I+D_AD_A^*)^{-1}r$ com $D_A$ obtida restringindo as
linhas do fator certificado ao complemento, pois $\eta<\delta$.
No caso de restrição use o próprio fator dessa restrição.
Isto substitui a perda escalar por antitonicidade da inversa.
Já a perda escalar ficou abaixo de $4{,}39\cdot10^{-221}$ em todos
os setores. Não se somam as duas perdas. [RESOLVENT, §2](RESOLVENT.md)
prova a versão para operadores e para projeções anisotrópicas.

## 5. Resultados da verificação

| $a$ | $p$ | $R,k$ | $i$ | Intervalo aberto contendo $\sigma_i$ | $\eta$ inferior a | Início do setor certificado | Piso |
|---|---:|---|---:|---|---:|---:|---:|
| 1,68 | 0 | 1536, 384 | 0 | $(2{,}4346,2{,}4347)10^{-143}$ | $3{,}389\,10^{-189}$ | 0 | $2^{-484}$ |
| 1,68 | 1 | 1536, 384 | 0 | $(1{,}1591,1{,}1592)10^{-137}$ | $3{,}393\,10^{-189}$ | 0 | $2^{-472}$ |
| 1,69 | 0 | 1536, 384 | 55 | $(-2{,}7568,-2{,}7567)$ | $3{,}761\,10^{-189}$ | 56 | $2^{-484}$ |
| 1,69 | 1 | 1536, 384 | 34 | $(-1{,}5424,-1{,}5423)10^{-3}$ | $3{,}767\,10^{-189}$ | 35 | $2^{-472}$ |
| 1,69 | 0 | 2048, 512 | 0 | $(1{,}6635,1{,}6636)10^{-146}$ | $2{,}341\,10^{-187}$ | 0 | $2^{-536}$ |
| 1,69 | 1 | 2048, 512 | 0 | $(8{,}5005,8{,}5006)10^{-141}$ | $2{,}343\,10^{-187}$ | 0 | $2^{-472}$ |

O resíduo de Gram e o piso na tabela referem-se à restrição indicada.
Os setores completos de ordem 1344 e 1472 usam 56 e 62 blocos.
A montagem usa 5120 bits de projeção no primeiro perfil e 6656 no
ampliado, 1536 no contato, 768 na redução, 2560 na parte angular e 1536
na correção. O teste de Gram começa em 1536 bits. Em 1,69 par ampliado,
o teste com $\delta=2^{-484}$ não produziu fator nem direção negativa.
De fato, o Schur é menor que $2\cdot 2^{-484}$, incompatível com a
positividade de $N-2\cdot 2^{-484}I$ pelo teste $(1,-A^{-1}b)$.
A repetição em 1792 bits com $\delta=2^{-536}$ deu o certificado.
Não é uma determinação do piso ótimo.

## 6. Obstruções e recuperação em 1,69

Os [diagnósticos](FAILURE_DIAGNOSTICS.json) conservam os componentes
assinados na mesma direção inteira $v$, com $v_i=2^{384}$. A divisão
por $\|v\|^2$ é feita para todos os termos. Para provar positividade na
mesma direção, o ganho tem de superar o déficit. Isso sozinho não
certificaria a matriz inteira.

| Índice e grau | Déficit contido em | Débito das bandas, módulo aproximado | Fração recuperável trocando só $y$ |
|---|---|---:|---:|
| 55, 110 | $(2{,}3200008,2{,}3200009)10^{-4}$ | 3,307633 | $<0{,}573\%$ |
| 34, 69 | $(1{,}3056553,1{,}3056554)10^{-8}$ | 0,000206866 | $<2{,}924\%$ |

As frações referem-se ao melhor $y=2^j$ com $-18\le j\le4$ e mapa
fixo. Em ambos os casos a melhor escolha nessa lista foi $1/256$.
Os intervalos separam o melhor ganho de todos os demais. Cerca de
89,94% e 90,04% de $\|u\|^2$ ficam além das primeiras 384 colunas.
Por isso, mantivemos $y$, a cabeça, as bandas e as reservas, ampliando
apenas os dois espaços de testes e a precisão de projeção.
Os novos Grams incluem todos os cruzados. O ganho de sinal foi
observado para o conjunto dessas mudanças.

Como controle independente do sinal físico, imponha $d=o=0$ no
polinômio de cada testemunha. Antes da minimização, desaparecem
os dois custos de banda e os dois termos exteriores. Permanecem os
custos completos dos testes, mesmo de colunas de $U$ que alcançam
as bandas altas. Logo um piso do valor físico normalizado é o
extremo inferior do quociente de Rayleigh menos os extremos superiores
de `high_bands`, `exterior_translation` e `exterior_log`, já com sinal.
Isto dá mais de $3{,}3084$ e $0{,}00020702$. Outra prova fixa também
$t=w=0$, usa $s$ original sem recuperar potências e conserva
`head + mixed + low` menos $e\|x\|^2/\|v\|^2$. Dá mais de $3{,}2912$
e $0{,}00020557$. Nenhum desses créditos é usado com $d,o$ livres.

## 7. Consequências físicas e limites

Nos setores completos, (1) implica, para qualquer vetor físico
$y$ nas primeiras 1050 coordenadas e $z'$ nos índices a partir de 1050,
$$
 W_a[y+z']\ge\delta\|y\|^2+s'\|y_{[256,1050)}\|^2
                     +(\delta+s')\|z'_{[1050,n)}\|^2
                     +s'\|z'_{[n,\infty)}\|^2 .
$$
Seguem os pisos na compressão e no Schur físico por minimização na
cauda. A parte de 1050 a $n-1$ pertence à matriz reduzida. Não há
coordenadas omitidas. A [ponte S30](S30_BRIDGE.md) trata separadamente
a extensão por momentos, a métrica e as obrigações sobre K400.

[RESOLVENT, §6](RESOLVENT.md) prova, para o fundo com as duas paridades,
$\lambda(L')\ge\min(\lambda(L),2^{-8})-2^{14}(L'-L)$
em $3{,}22\le L\le L'\le3{,}39$. Um piso comum $2^{-S}$, com
$S=484,536$ nas duas montagens, permite acrescentar $2^{-S-16}$
à semilargura conservando $2^{-S-1}$. O recorte de baixa energia de
[UNIFORM_EXTENSION, §5](UNIFORM_EXTENSION.md) também prova as duas
desigualdades de projeção propostas para $3{,}22\le L\le3{,}38$,
já que o piso comum nesse intervalo é pelo menos $2^{-536}$.
O procedimento não demonstra positividade em janelas arbitrárias.
