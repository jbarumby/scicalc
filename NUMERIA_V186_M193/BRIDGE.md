# A cabeça física de 1050 modos e a geometria de S30

## O que foi demonstrado

Nesta página $W$ é a forma física de S37 na semilargura racional
autenticada em V97. Todos os índices são por paridade, a partir de
zero. O resultado de [M192R1](../NUMERIA_V186_M192R1/PROOF.md) e a
[auditoria](AUDIT.md) fornecem $W[f]\ge\delta_p\|f\|^2$ em todo o
domínio de forma, com $\delta_0=2^{-376}$ e $\delta_1=2^{-364}$.
Daí seguem a positividade da cabeça polinomial de 1050 modos e a de
seu complemento de Schur após eliminar a cauda infinita.

| Objeto em cada paridade | Consequência verificada |
|---|---|
| Cabeça física de Legendre $E_{1050}$ | Piso $\delta_p$, inclusive todas as combinações dos graus $2000+p,\ldots,2098+p$ em passos de dois com os anteriores. |
| Cauda $Q_{1050}$ | Piso físico maior que $0{,}674$ nas duas paridades. |
| Acoplamento de $E_{1050}$ com toda a cauda | A desigualdade de Schur da seção 1 controla o cruzado completo. |
| Geometria enriquecida de 1012 e 1062 coordenadas | Pisos físicos na métrica de síntese e pisos explícitos para os blocos de 400, 450 e 50 modos após eliminação. |
| Matriz histórica K400 | Seu vínculo analítico com $W$ continua pendente. Os resultados acima independem dessa identificação. |

Os campos físicos específicos do certificado identificam essas
conclusões. A marca histórica ampla de 1050 permanece falsa, assim
como a ponte S30, L2, L3 e RH. Nenhum resultado daqui é transportado
automaticamente para outra semilargura.

## 1. A obrigação física dos 1050 modos

Escreva $E_N$ para a síntese isométrica dos primeiros $N$ modos e
também, quando conveniente, para sua imagem. Seja $Q_N=I-E_NE_N^*$.
Para $N=1000,1050$ ponha
$H_N=E_N^*WE_N$, $C_N=Q_NWE_N$ e $T_N$ o operador da forma de $W$
restrita à imagem de $Q_N$. A transformada de um polinômio na
janela decai como $O(1/t)$ por integração por partes. Portanto
ele está no domínio do operador, inclusive após multiplicar a
transformada pelo símbolo logarítmico. Assim $C_N$ é limitado.
A restrição de forma é fechada e densa no complemento, pois subtrair
a projeção finita preserva o domínio de forma.

A cota diagonal na cauda de M192R1 dá, para $n=2N+p$,

$$
T_N\succeq d_N I,\qquad
d_N=-\tfrac12\log\!\left(\frac{4a^2}{(2n-1)(2n+3)}\right)
 -\log(2\pi)-c_0-\tau-\pi_{193}.
$$

Aqui $a$ é a semilargura, $c_0$ é a cota espacial e $\tau,\pi_{193}$
são os limites dirigidos das perdas da digama e do polo de M192R1.
Basta restringir o bloco de cauda pura em $Q_{193}$ a $Q_N$,
usar a monotonicidade da diagonal e descartar parcelas positivas
inteiras. Para essa cota isolada a cabeça $E_{193}$ está zerada.
Nenhum débito misto precisa ser acrescentado. Os pisos abaixo foram
arredondados para baixo.

| Corte $N$ | $p=0$ | $p=1$ |
|---|---:|---:|
| 1000 | 0,6253144191 | 0,6258141729 |
| 1050 | 0,6740926930 | 0,6745686605 |

Para $u\in\mathbb C^N$, a minimização na cauda tem solução
$y_*=-T_N^{-1}C_Nu$, que pertence ao domínio do operador $T_N$.
Completando o quadrado e usando a ortogonalidade,

$$
\begin{aligned}
u^*(H_N-C_N^*T_N^{-1}C_N)u
 &=\inf_{y\in Q_N\mathcal D} W[E_Nu+y] \\
 &=W[E_Nu+y_*]
 \ \ge\ \delta_p(\|u\|^2+\|T_N^{-1}C_Nu\|^2).
\end{aligned}
$$

Esta é uma desigualdade em **todas** as direções da cabeça. Em
particular $C_N^*T_N^{-1}C_N\preceq H_N-\delta_p I$.
Há uma consequência mais forte. Pela seção 7 da auditoria,
com $s=2^{-30}$,

$$
W \succeq \delta_p E_{193}E_{193}^* + s Q_{193}.
$$

Assim o Schur físico de ordem 1050 domina
$\operatorname{diag}(\delta_p I_{193},s I_{857})$. O mínimo nas
primeiras 1000 coordenadas deixa piso $s$ nas 50 finais. Essa
estimativa usa a ortogonalidade exata das projeções e vale mesmo
se as coordenadas eliminadas forem escolhidas depois das restantes.

A conclusão não requer que se materializem cinco centenas de milhares
de entradas da matriz de cabeça. Minimizar em mais um subconjunto
ortogonal das coordenadas mantém o piso nas outras. Assim se podem
eliminar, por exemplo, a cauda e os primeiros 1000 modos para reter
os últimos 50. As parcelas do minorante de M192R1 já estão incorporadas
ao piso $\delta_p$ e não são descontadas novamente.

## 2. Reconstrução dos doze momentos e da matriz de contato

O script [bridge193.py](bridge193.py) verifica por SHA-256 a tabela
V86, os dados V87, os nós e o Gram preparados em V97, a geometria V127,
os recibos S30 e S43 e os certificados R1. A reconstrução segue os
suportes de [V87](../NUMERIA_P93V87/refine.py) e a interpolação
de [V95A](../NUMERIA_P93V95A/nodes.py). Nos blocos 68, 175 e 424
usam-se, respectivamente, os extremos inteiros
$(84258,84276)$, $(107610,107628)$ e $(170839,170856)$ divididos por
16. Para cada bloco $B$ de centro $m_B$ e comprimento $l_B$, os vetores
são

$$
w_{Bj}=\int_B d_B(t)(t-m_B)^j k_{p,t}\,dt,\qquad
j=0,1,2,3,\qquad
k_{p,t}(x)=\frac{1}{\sqrt\pi}
\begin{cases}\cos(tx),&p=0,\\ \sin(tx),&p=1.\end{cases}
$$

As densidades $d_B$ são funções constantes por célula de largura
$h=1/1024$. Recalculamos seus valores inteiros em milionésimos.
Se $\alpha$ é a parte arquimediana de S37 e
$D(t)=\sum_{q=r^k\le19}2(\log r)\cos(t\log q)/\sqrt q$, na célula
$[v,v+h]$ centrada em $m$ toma-se o teto, em milionésimos, de

$$
2-\alpha(v)+D(m)+|D'(m)|h/2+
\tfrac{h^2}8\sum_{q=r^k\le19}
2(\log r)(\log q)^2/\sqrt q .
$$

Usa-se a parte positiva limitada pela célula-pai V86.
A decisão de teto é intervalar a 256 bits. As doze potências até 19
definem as **funções de teste históricas**. O operador físico avaliado
nessas funções inclui também a potência 23 exatamente uma vez.
Não há aqui premissa de que a tabela V86 controle o operador físico.

Calculam-se exatamente os momentos de ordem 0 a 130 dessas funções
escalonadas, integrando monômios por célula com números racionais.
Conferem-se massa e momentos centrais 6 e 8 em V87. Nos 128 nós
racionais distintos por bloco, a integral dos polinômios cardinais
de Lagrange vezes $d_B(t)(t-m_B)^j$ fornece os pesos. Suas normas
$\ell^1$ racionais conferem com V97. Para cada vetor o erro em norma é
no máximo

$$
\epsilon_{Bj}=
\frac{2(\int_Bd_B)(l_B/2)^j(al_B)^{128}}{128!}.
$$

De fato a norma da derivada de ordem 128 de $k_{p,t}$ é no máximo
$\sqrt{2a/\pi}a^{128}<2a^{128}$. Aplicam-se o resto escalar de
interpolação contra vetores unitários reais e o limite $l_B$ em
cada um dos 128 fatores. Todos os vetores em questão são reais.
A prova passa ao espaço complexo por complexificação. As doze cotas
racionais coincidem com as de V97.

Seja $X$ a síntese dos doze vetores e $\widetilde X$ sua aproximação
por nós. Para o Gram usa-se diretamente

$$
\langle k_{p,t},k_{p,u}\rangle
=\frac1\pi\left(
\frac{\sin(a(t-u))}{t-u}+(-1)^p\frac{\sin(a(t+u))}{t+u}
\right),
$$

com valor $a$ na primeira fração em $t=u$. Os coeficientes de
Legendre, $n=2i+p$, são
$(-1)^i\sqrt{2a(2n+1)/\pi}\, j_n(at)$, onde $j_n$ é a função
de Bessel esférica. A avaliação independente usa diretamente as
recorrências nas bolas de Arb a 1408 bits para os graus 0 a 2101.
O cálculo recusa qualquer coluna de contato com raio acima de
$2^{-400}$.

Para $G=X^*Q_{600}X$ usa-se o Gram bruto dos nós menos as
projeções sobre $E_{600}$. O erro da entrada $(i,j)$ é limitado por
$\epsilon_i\|\widetilde X_j\|+\epsilon_j\|\widetilde X_i\|
+\epsilon_i\epsilon_j$, pela contração da projeção ortogonal.
O erro de cada coeficiente de Legendre é no máximo $\epsilon_i$.
As 144 entradas do Gram por paridade são confrontadas com os recintos
de V97. Cholesky fornece $G=LL^*$ e $U=Q_{600}X L^{-*}$ é uma
isometria de dimensão 12. Seus vetores são suaves na janela, logo
pertencem ao domínio do operador pelo mesmo argumento de integração
por partes.

Para $F_N$ a síntese dos modos de índices $[600,N)$,
$J_N=F_N^*U$ tem dimensão $(N-600)\times12$. Calcula-se por
$J_N^*=L^{-1}X^*F_N$ com o Gram recalculado. Há 600 comparações
por paridade no prefixo de V127. O compromisso SHA-256 do novo
$J_{1050}$ usa os extremos inteiros arredondados para fora na malha
$2^{-320}$, na ordem de linhas, depois colunas. Cada entrada é um
par de inteiros decimais separados por vírgula seguido de uma quebra
de linha LF.

O cotejo com o membro histórico J3600 usa [historical.py](historical.py)
para regenerar o JSON de S15 na aritmética original a 768 bits,
verificando seu SHA-256. A função de auditoria, quando recebe esse
objeto, exige que os recintos recalculados intersectem as primeiras
450 linhas, totalizando 5400 comparações por paridade. O cálculo dos
pisos independe desses recintos históricos. A execução isolada sem
J3600 assinala a ausência desse cotejo por um valor nulo.

## 3. Quantas direções separam as cabeças

Sejam $A_0=[E_{600},U]$, $V_N=(I-UU^*)F_N$ e
$G_N=V_N^*V_N=I-J_NJ_N^*$. A imagem da síntese
$[A_0,V_N]$ é $E_N+\operatorname{ran}U$. O espaço $A_0$ é
ortogonal a $V_N$ e seu Gram é a identidade. O menor autovalor de
$G_N$ coincide com o de $A_N=I_{12}-J_N^*J_N$. Ponha
$J_{1050}=[J_{1000}^*,J_+^*]^*$ com $J_+$ de ordem $50\times12$.
O complemento de Schur das primeiras 400 coordenadas em $G_{1050}$ é

$$
G_+=I_{50}-J_+ A_{1000}^{-1}J_+^*.
$$

A fórmula segue de
$I+J_{1000}^*G_{1000}^{-1}J_{1000}=A_{1000}^{-1}$.
Por igualdade dos valores singulares não nulos, o menor autovalor
de $G_+$ é o mínimo de
$v^*A_{1050}v/(v^*A_{1000}v)$ para $v\ne0$.

| Menor autovalor, arredondado para baixo | Par | Ímpar |
|---|---:|---:|
| $G_{1000}$ | 0,824500523641735 | 0,822946481892592 |
| $G_{1050}$ | 0,799040084896287 | 0,797448654452263 |
| $G_+$ | 0,968512215135342 | 0,968531641679546 |

Para os três mínimos a bisseção produz intervalos de largura
$2^{-56}$. Em cada passo, elimina-se simetricamente uma matriz
$B-tA$ de ordem 12. Todos os pivôs positivos provam a cota
inferior. Um pivô estritamente negativo após pivôs positivos
prova a cota superior por congruência. Um pivô contendo zero
interromperia a verificação. Os dois primeiros intervalos estão
contidos nos recintos da auditoria S43. Para os pisos físicos abaixo
usam-se ainda verificações de Cholesky separadas dos deslocamentos
$41/50$, $79/100$ e $24/25$.

### Mudança explícita para os momentos do novo corte

A [V97](../NUMERIA_P93V97/README.md) requer o transporte da base
quando o corte ultrapassa 600. Para $N=1000,1050$, forme diretamente
$L_NL_N^*=X^*Q_N X$ com diagonal positiva e ponha
$U_N=Q_N X L_N^{-*}$. Então

$$
X^*Q_N X=L A_N L^*,\qquad
U=F_N J_N+U_N (L^{-1}L_N)^*,\qquad
Z_N=\begin{pmatrix}J_N\\ (L^{-1}L_N)^*\end{pmatrix}.
$$

A primeira identidade vem da subtração das projeções em $F_N$ e a
segunda de $Q_{600}=F_NF_N^*+Q_N$. Assim $Z_N^*Z_N=I_{12}$ e
$[F_N,U_N]Z_N=U$. Na base ortonormal $[E_{600},F_N,U_N]$, o projetor
antigo sobre $[E_{600},U]$ fica
$\operatorname{diag}(I_{600},Z_NZ_N^*)$. A representação de seu
complemento no espaço maior é
$\operatorname{diag}(0,I-Z_NZ_N^*)$.

Para conferir a identidade aritmeticamente, o programa calcula
$X^*Q_N X$ a partir do Gram bruto e das primeiras $N$ colunas de
Legendre com o erro de interpolação. A inversa do quadrado da norma de
Frobenius de $L_N^{-1}$ dá um piso positivo do Gram. Para cada corte
e paridade, as 144 entradas do fator $L_N$ têm interseção com as de
$L\operatorname{chol}(A_N)$. As 144 entradas de $Z_N^*Z_N-I$
contêm zero com módulo máximo abaixo de $2^{-380}$. A igualdade
exata decorre das identidades de projeção acima.

### Dimensões

A Cholesky de $J_+^*J_+$ prova **posto 12** em ambas as paridades.
Se $F_+$ sintetiza os 50 modos seguintes a $E_{1000}$, o vetor $F_+z$
é ortogonal à cabeça enriquecida de S30 se e somente se $J_+^*z=0$.
Há, portanto, exatamente **38 direções independentes** desse tipo por
paridade. Por outro lado, $A_{1050}$ positivo significa que nenhuma
combinação não nula das 12 colunas de $U$ pertence a $E_{1050}$.
Assim

$$
(E_{1000}+\operatorname{ran}U)\cap E_{1050}=E_{1000}.
$$

Todas as 50 direções acrescentam dimensão à soma dos espaços. O
subespaço de 38 acima satisfaz a condição adicional de ortogonalidade.

## 4. Uma ponte de formas e o que falta na montagem histórica

Para qualquer mudança de coordenadas invertível $R$ de ordem 612,
ponha $S_N=[A_0R,V_N]$. Temos a desigualdade física

$$
S_N^* W S_N\succeq
\operatorname{diag}(\delta_p R^*R,sG_N).
$$

Com efeito, $V_N$ tem imagem em $Q_{600}\subset Q_{193}$ e é
ortogonal tanto a $A_0R$ quanto ao complemento da imagem de $S_N$.
A contribuição em $s Q_{193}$ de $V_N$ é aditiva, ainda que os
demais vetores tenham componentes na cauda. A desigualdade vale
inclusive após minimizar livremente nesse complemento. Esse complemento está contido em
$Q_N$ e seu operador tem piso pelo menos $d_N$ da seção 1.
Minimizar também nas 612 coordenadas da esquerda deixa piso
$sG_N$. Isto fornece pisos euclidianos de
$s(41/50)$ para 400 coordenadas e $s(79/100)$
para 450 coordenadas. Minimizar nas primeiras 400 das 450
deixa piso $s(24/25)$ nas 50 finais, pelo Schur métrico.
Nenhuma estimativa da condição numérica de $R$ é necessária.
A inclusão da cabeça puramente polinomial é explícita. Dadas
coordenadas $(x,z)$ de $[E_{600},F_N]$, use
$(R^{-1}(x,J_N^*z),z)$ em $S_N$.

A [S30](../NUMERIA_V186S30/PROOF_V186S30.md) usa $N=1000$, com
$600+12+400=1012$ coordenadas. A matriz K400 já passou por uma
eliminação com relaxação da inversa das primeiras 612 coordenadas.
A segunda divisão é de $150+250$. O corte remoto dos débitos é
3600. Para $a_0>0$, $h=9a_0/(10\nu)$, $b=a_0-h\nu$ e
$0<x<\nu=\|R\|_F^2$ a relaxação satisfaz

$$
\frac1{a_0}+\frac{hx}{a_0 b}-\frac1{a_0-hx}
=\frac{h^2x(\nu-x)}{a_0b(a_0-hx)}>0.
$$

Os autovalores de $R^*R$ obedecem a essas condições se $R$ é
invertível. Logo essa operação perde informação nas direções em
que atua o cruzado. Ainda há outra obstrução lógica. Para qualquer
vetor unitário $v$ nas 38 direções identificadas, substituir $W$ por
$W-\lambda vv^*$ preserva a compressão antiga, mas, para
$\lambda>W[v]$, torna negativa uma direção em $E_{1050}$.
Isto mostra por que a antiga compressão, isoladamente, era insuficiente.

A desigualdade física acima resolve as obrigações de positividade
na geometria comum. Ela não estabelece uma ordem de Loewner entre
o Schur físico e a matriz numérica K400. Restam para essa identificação
o vínculo da cabeça transformada e dos cruzados anteriores à eliminação
com o mesmo operador, os termos de polo e borda, as quadraturas e
os débitos das bandas e omissões. Os recibos originais S30 são
autenticados como documentação do cálculo condicional. Nenhum
débito da S30 é adicionado à forma S37.

## 5. Separação quantitativa entre as duas projeções

Escreva $P_{\rm loc}=A_0A_0^*$. Para $N=1000,1050$,

$$
\|P_{\rm loc}Q_N\|^2
=\|U^*Q_N U\|
=\lambda_{\max}(A_N)
=1-\lambda_{\min}(I-A_N).
$$

De fato $Q_NE_{600}=0$ e $U^*Q_NU=I-J_N^*J_N$.
Aplicamos ao último mínimo a mesma bisseção por congruência,
agora com largura $2^{-128}$. O campo
`projection_leakage_squared` contém o intervalo resultante.
Em ambas as paridades e nos dois cortes a norma ao quadrado é
maior que $0{,}9999999$. Para 1050 ela pertence a
$(0{,}9999999091,0{,}9999999092)$ no par e
$(0{,}9999999127,0{,}9999999128)$ no ímpar.
Logo $Q_{1050}$ não toma valores no complemento de $P_{\rm loc}$.
Apenas restringir o teto localizado de $49/25$ ao complemento
polinomial seria inválido. A [auditoria S37](../NUMERIA_V186S37/replay/AUDIT_REPLAY_FULL/AUDIT_CHAIN.md)
registra também um contraexemplo com a reserva histórica $1/16$.
Nenhum desses tetos foi usado na diagonal física acima.

## 6. O polo físico não está exatamente localizado

Seja $\Pi_N$ a projeção em $E_N+\operatorname{ran}U$ para
$N=600,1000,1050$. Ponha $v=\operatorname{proj}_{H_p}e^{x/2}$,
$n=2N+p$ e $t=a/2$. Para índices $m$ da paridade, a fórmula de
Rodrigues e $m$ integrações por partes dão

$$
\beta_m=\langle e_m,v\rangle
=\sqrt{a(2m+1)/2}\frac{t^m}{2^m m!}
\int_{-1}^1(1-u^2)^m\cosh(tu)\,du .
$$

Os zeros de ordem $m$ em ambos os extremos anulam as bordas.
Integrando a potência sem o cosseno hiperbólico obtemos

$$
L_m \le \beta_m\le L_m\cosh t,\qquad
L_m=\sqrt{2a(2m+1)}\, t^m\,\frac{2^m m!}{(2m+1)!}.
$$

O quociente $L_{m+2}/L_m$ decresce com $m$ e a partir de $n$
é no máximo $r=\sqrt{(2n+5)/(2n+1)}\,t^2/((2n+3)(2n+5))$.
Ponha $T=L_n\cosh t/\sqrt{1-r^2}$. Temos $\|Q_N v\|\le T$
e $\|Q_{N+1}v\|\le rT$. Recalculamos por mais uma coluna de Bessel
a fração $h=\|U_N^*e_n\|^2=\|L_N^{-1}X^*e_n\|^2$,
com $U_{600}=U$ e $L_{600}=L$. O mesmo erro de interpolação
da seção 2 se aplica. Como $\|(I-\Pi_N)e_n\|^2=1-h$,
a desigualdade triangular dá nas seis verificações

$$
0<L_n\sqrt{1-h}-rT\ \le\ \|(I-\Pi_N)v\|\ \le\ T.
$$

A compressão do polo $D=2(-1)^p vv^*$ ao complemento tem, portanto,
um autovalor não nulo de sinal $(-1)^p$. Por outro lado,

$$
\|D-\Pi_N D\Pi_N\|\le 4\|v\|T
\le 4\sqrt{2\sinh a}\,T<2^{-12000}.
$$

Basta escrever a diferença de produtos exteriores em dois termos,
cada um contendo um fator $(I-\Pi_N)v$. Em particular a **forma
física com o polo projetado** ainda tem piso $\delta_p-2^{-12000}$
para cada uma dessas projeções. Esta é uma estimativa alternativa
em norma física. Após congruência pela síntese $S$ o erro é limitado
em forma por $2^{-12000}S^*S$. Não se subtrai essa estimativa da
prova original, que já trata o polo. Para aplicá-la à S30 seria
necessário identificar a representação e as cargas históricas usadas
para esse termo.

## 7. Critério de Birman–Schwinger para os canais físicos S32

Há também uma consequência para o operador explicitamente definido
na [cadeia S37, seção 2](../NUMERIA_V186S37/replay/AUDIT_REPLAY_FULL/AUDIT_CHAIN.md).
Seja $B$ a forma com multiplicador $\max(\alpha,5)$, as mesmas
translações e apenas o polo positivo no par. Seja $Y$ a aplicação
nos canais $\sqrt{(5-\alpha)_+}K_p$ e, só no ímpar,
$\sqrt{2}\langle v,\cdot\rangle$. Então $W=B-Y^*Y$.
Pelo teto espacial $B\succeq(5-c_0)I\succ(31/100)I$.
Na série da digama em $x=1/4$, cada termo de
$\Re\psi(x+iy)-\psi(x)$ é
$y^2/((k+x)((k+x)^2+y^2))\ge0$ para $k\ge0$.
Por Plancherel e $\|v\|^2\le2\sinh a$ segue

$$
\|Y\|^2\le 5+\log\pi-\psi(1/4)+4p\sinh a<21.
$$

Para todo $f$ no domínio de forma,
$B[f]\ge\delta_p\|f\|^2+\|Yf\|^2
\ge (1+\delta_p/21)\|Yf\|^2$.
Como $B^{-1/2}$ leva o espaço ao domínio de forma,

$$
\|YB^{-1}Y^*\|=\|YB^{-1/2}\|^2
\le 1-\frac{\delta_p}{21+\delta_p}<1-\delta_p/22 .
$$

O campo `physical_S32` registra limites dirigidos, incluindo um
piso para a diferença até 1. A dedução usa a prova física já feita.
Não identifica os canais históricos S27B/S28 nem a matriz K400.
