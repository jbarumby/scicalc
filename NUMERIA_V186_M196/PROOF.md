# M196 · Prova de positividade física até o contato de 31 e além dele

Para $W_a$ na janela centrada de semilargura $a$ e $p=0,1$
respectivamente par e ímpar, provamos
$$
 W_a[f]\ge 2^{-536+12p}\|f\|^2,\qquad 0<a\le43/25 .
$$
Ambas as paridades ainda têm piso $2^{-537}$ até $43/25+2^{-551}$.
As cotas mais fortes da [M195](../NUMERIA_V186_M195/PROOF.md) e
anteriores em suas respectivas geometrias continuam válidas.

## 1. Hipóteses e normalização

Usamos a M195 no commit
`59fe94461f573812e71e1f237cc3e20348d4f46b`. O SHA-256 do manifesto,
fixado em [replay196.py](replay196.py), é
`b3968aad2eb2ae7244ee546c2b2ffd1d8971a2c07b2a6e7979cb0356294d23fd`.
A prova usa os lemas de redução da [M195, §§1–4](../NUMERIA_V186_M195/PROOF.md)
e as verificações de domínio da [M193](../NUMERIA_V186_M193/AUDIT.md).
Os parâmetros substituídos e os casos que exigiram um novo argumento
constam abaixo. Nada se supõe sobre a posição dos zeros.

Seja $F(t)=\int_{-a}^a f(x)e^{itx}dx$. Exigimos $f\in L^2$ complexo e
$\int\log(2+|t|)|F(t)|^2dt<\infty$. A forma é
$$
 W_a[f]=\int(\Re\psi(1/4+it/2)-\log\pi)|F(t)|^2\frac{dt}{2\pi}
 -\langle f,\mathcal A f\rangle+
 \iint 2\cosh((x-y)/2)\overline{f(x)}f(y)\,dx\,dy .
$$
Com extensão por zero, $\mathcal A$ é a soma de translações
por $\pm\log q$, de peso $\Lambda(q)/\sqrt q$ em **cada** sentido,
para potências primas $q$ com $\log q<2a$. A forma é fechada e
invariante por reflexão. A realização autoadjunta, o cruzado com
uma nova faixa e a energia de saltos são dados em
[WEIGHTED_RESOLVENT, §1](WEIGHTED_RESOLVENT.md).
Usa-se a base ortonormal $\sqrt{(2m+1)/(2a)}P_m(x/a)$ com
$m=2i+p$. Na inclusão por zero de uma janela centrada menor,
a norma, a paridade e a forma são conservadas. Termos adicionais de
translação têm interseção de medida zero, inclusive na igualdade
de contato. Assim cada prova de setor inteiro vale para toda janela menor.

## 2. Novos parâmetros

[contact196.py](contact196.py) compara duas enumerações do suporte.
Temos $\log29<3{,}42<\log31<3{,}44<\log32$. Para o novo deslocamento,
$$
 1{,}716993602242572<\tfrac12\log31<1{,}716993602242574,\qquad
 0{,}61676230901763< w=\frac{\log31}{\sqrt{31}} <0{,}61676230901764 .
$$
Ponha $d=\log31/a$ e $l=(2-d)_+$. A integração em uma interseção
de comprimento $al$, com reflexão para o segundo sentido, dá
$-wl$ no modo constante e $wl(3d^2-l^2)/4$ no linear, já com o sinal
de $-\mathcal A$. Os valores são zero em 1,71. Em 1,72 são cerca de
$-0{,}00215608468$ e $+0{,}00644565541$. As três sondagens de 29,
31 e $32=2^5$ são controles exclusivos de suporte e normalização.

A cabeça exata tem $H=256$ modos **por paridade**, com 5312 termos
de momentos refletidos de Hurwitz a 3136 bits. Vale $3a/2<\pi$.
Cada peça polinomial tem grau até $4(H-1)+2p$ e ordem suficiente
de Gauss–Legendre $2H-1+p$. Para as primitivas espaciais expandidas
usamos o grau $4(H+2048-1)+2p$. O teto $c_0$ da norma de
$\mathcal A$ vem da varredura de Schur em 262144 células,
com arredondamento superior em unidades $2^{-48}$.
Os pesos e saltos são recalculados. Veja os racionais em `head.cap`.

| $a$ | Sentidos | Peças | $c_0$ menor que | Painel final | $n$ | $d_n$ maior que | $d_{6000}$ maior que |
|---|---:|---:|---:|---:|---:|---:|---:|
| $171/100$ | 32 | 33 | 5,632748 | 299 | 1728 | 0,14089 | 1,38558 |
| $43/25$ | 34 | 35 | 5,705064 | 297 | 1856 | 0,13419 | 1,30743 |

O painel 302 antigo viola $302a<512$. Tomamos o maior inteiro
estritamente abaixo de $512/a$. A diagonal $d_i$ definida no §3 é
crescente. No corte antigo 1472 dá valores entre $-0{,}020$ e
$-0{,}019$ para 1,71 e entre $-0{,}098$ e $-0{,}097$ para 1,72.
[geometry196.py](geometry196.py) seleciona o primeiro ponto na malha
de passo 64 a partir de 1472 que excede $3/25$, comprovando também
o valor no ponto anterior. Assim se pode inverter a banda alta.
A margem de $3/25$ é um critério de escolha, sem papel como premissa
para o sinal físico.

## 3. Partição sem lacunas e livro de débitos

Escreva $v=(x,u)$, $z=(u,d,o)$. Os intervalos de índices são
$$
 \underbrace{[0,H)}_x,\quad \underbrace{[H,n)}_u,\quad
 \underbrace{[n,3000),[3000,6000)}_d,\quad
 \underbrace{[6000,\infty)}_o .
$$
O argumento vale no domínio de forma inteiro. As projeções finitas
retiram polinômios, portanto preservam esse domínio.

1. Com $b_m=4a^2/((2m-1)(2m+3))$ e
   $P_j^2=\prod_{k=0}^{j-1}b_{2H+p-k}$, o resto da digama depois da
   ordem 20 custa no máximo
   $\epsilon=\sum_{j=21}^{32}|c_j|P_{2j}+C_{32}P_{66}$,
   onde $c_j=(-1)^{j+1}4^j B_{2j}(1/4)/(2j)$. As 66 primitivas
   sucessivas têm extremos nulos pelo grau mínimo. Reproduzem-se
   os 34 momentos de Binet e os coeficientes com [analysis196.py](analysis196.py).
   A identidade $\int_0^\infty t^{2j-1}/(e^{2\pi t}-1)\,dt
   =|B_{2j}|/(4j)$ é usada só no eixo real.
   Arb dá $\epsilon<1{,}075\cdot10^{-87}$ e
   $1{,}373\cdot10^{-87}$ respectivamente. O custo por painéis
   é somente comparativo. Há 210 cruzamentos com $j+l<20$
   entre $H+j$ e $H-1-l$, com verificação independente dos sinais.
2. Com $s=2^{-30}$ e $\pi_H,\rho$ os custos de polo na cauda e no
   cruzado, a diagonal de partida é
   $d_i=-\frac12\log b_{2i+p}-\log(2\pi)-c_0-\pi_H
   -\epsilon-\sum_{j=1}^{20}|c_j|P_j^2-2s$.
   Uma reserva paga o cruzado misto por $\omega/s$ na cabeça,
   $\omega=(\epsilon+\rho)^2$, com extremos superiores dirigidos.
   A outra permanece explícita.
3. A correção de resolvente $Z_6$ da
   [M192R1, §3](../NUMERIA_V186_M192R1/PROOF.md) atua nas três
   faixas finitas da cauda. Recuperam-se por tangentes de quadrados
   positivos os resíduos de translação $c_0I-\mathcal A_{QQ}$ e
   logarítmico $\log(|t|/(2\pi))_{QQ}+\frac12\log D+\log(2\pi)I-Z_6$,
   com $D_{ii}=b_{2i+p}$. Cada tangente é a desigualdade
   $R[z]\ge 2\Re R(z,w)-R[w]$ para o respectivo resíduo positivo.
   Usam-se 2048 e 512 colunas, respectivamente. Os suportes podem
   se sobrepor porque as duas formas residuais são distintas.
4. As bandas $d$ são minimizadas uma vez com Grams conjuntos e
   pivôs LDL positivos. O custo exterior é
   $((1+y)Z+(1+1/y)L_o)/d_{6000}$ com $y=1/128$,
   $Z$ o Gram residual das translações e $L_o$ o majorante do Gram
   logarítmico conjunto de ordem angular 20. É a desigualdade de
   Young sobre a soma dos dois cruzados exteriores. O mapa auxiliar
   diádico $B$ de $v$ para os testes é inserido no funcional
   **original** da [M195, §3](../NUMERIA_V186_M195/PROOF.md).
   A avaliação conjunta em [reduced](../NUMERIA_V186_M195/produce195.py)
   evita repetir a correção matricial por direção, faixa ou prefixo.
5. A tangente positiva da perda de potências é tomada em
   $[H,n-20)$. As potências chegam no máximo até $n-1$. Para uma
   reserva final $0<t<s$, [refine](../NUMERIA_V186_M193/powers.py)
   devolve $2(s-t)\|u\|^2$ e acrescenta somente
   $\omega(1/t-1/s)\|x\|^2$ de débito misto. É lícito manter as
   perdas anteriores em $d,o$ descartando ali a folga positiva.

Obtemos, com $N_t$ a matriz final de ordem $n$,
$$
 \boxed{W_a[x+z]\ge N_t[v]+t\|z\|^2 .}                     \tag{1}
$$
A projeção usa 6656 bits, os contatos 1536, a montagem 768, o
cálculo angular 2560, o refinamento e o primeiro Gram 1536.

## 4. Dois testes certificados

Em ordem inversa a Cholesky de centro propõe um fator diádico, em
blocos de até 24, para $N_t-2\delta I$. Desfaz-se a permutação e
verifica-se, com as bolas originais em todas as entradas,
$$
 \eta=\max_i\sum_j\sup|(N_t-DD^*-2\delta I)_{ij}|<\delta .
$$
A simetria dá a mesma cota para a norma do erro. Portanto
$N_t\succeq\delta I$ e (1) implica o piso físico $\delta$ pois
$t>\delta$. No caso de direção negativa verifica-se o Gram em
$[1,n)$ e o sinal do quociente **sem** deslocamento na matriz inteira.
Em todos os Grams aceitos $\eta<3{,}51\cdot10^{-187}$.

Isole o índice 0 escrevendo $N_t=\left(\begin{smallmatrix}c&b^*\\
 b&A\end{smallmatrix}\right)$. O Gram inteiro ou o restrito dá
$A\succeq\delta I$. Para a solução aproximada diádica $\xi$, ponha
$r=b-A\xi$ e $q=c-2\Re(b^*\xi)+\xi^*A\xi$. Expandir o quadrado do
resíduo na métrica inversa dá
$$
 q-\|r\|^2/\delta\le q-r^*A^{-1}r=\sigma_0\le q .
$$
As decisões usam os extremos diádicos dos certificados, não as
aproximações de leitura. Os intervalos abaixo foram alargados para fora.

| Arquivo | $t$ | Intervalo aberto de $\sigma_0$ | Piso do setor inteiro |
|---|---:|---:|---:|
| [171-0](certificates/171-0.json) | $2^{-49}$ | $(6{,}1695,6{,}1696)10^{-153}$ | $2^{-536}$ |
| [171-1](certificates/171-1.json) | $2^{-49}$ | $(3{,}4103,3{,}4104)10^{-147}$ | $2^{-524}$ |
| [172-0](certificates/172-0.json) | $2^{-49}$ | $(-4{,}5775,-4{,}5774)10^{-156}$ | somente restrição |
| [172-1](certificates/172-1.json) | $2^{-49}$ | $(1{,}1442,1{,}1443)10^{-150}$ | $2^{-524}$ |
| [balanced-0](certificates/balanced-0.json) | $2^{-54}$ | $(2{,}0979,2{,}0980)10^{-156}$ | $2^{-536}$ |

## 5. Obstrução e correção dirigida

Em 1,72 par, o complemento é positivo e o Schur negativo. Por
congruência há exatamente uma direção negativa no sentido do índice
de inércia desse minorante. A coordenada isolada é o grau 0.
O vetor inteiro $v$ começa em $2^{384}$ e tem outras coordenadas.
O sinal não é uma afirmação sobre o polinômio constante isolado.
A conta direta e a soma das 14 parcelas em
[FAILURE_DIAGNOSTICS](FAILURE_DIAGNOSTICS.json) envolvem o quociente
em $(-1{,}01483,-1{,}01482)10^{-156}$.

* Fixando $d=o=0$ no **mesmo polinômio**, as duas minimizações altas
  e o débito do exterior são dispensáveis. Usando as mesmas tangentes
  podemos retirar `high_bands`, `exterior_translation` e
  `exterior_log`. O piso físico nessa direção normalizada supera
  $1{,}4227\cdot10^{-157}$. Isto não permite retirar esses custos no
  problema acoplado.
* Mantidos $v$ e $B$, trocar $y$ por $2^{-8}$ dá o melhor ganho na
  grade de expoentes de $-18$ a 4, inferior a $9{,}77\cdot10^{-6}$
  do déficit. Mantemos $y$.
* Seja $X=\|x\|^2/\|v\|^2$. O valor de $1-X$ é aproximadamente
  $4{,}90663035\cdot10^{-142}$. Como só a reserva varia, a diferença
  em (1) na matriz reduzida normalizada é exatamente
  $$
    G(j)=2(2^{-49}-2^{-j})(1-X)-X\omega(2^j-2^{49}).
  $$
  A conta racional em [balance196.py](balance196.py) usa os
  extremos diádicos de `eps` e `rho` empregados em `refine`.
  A concavidade estrita em $j$ e as comparações com 53 e 55
  provam que 54 maximiza o ganho entre expoentes inteiros.
  O quociente segue negativo em 50 e fica positivo em 51.
  Em 54 o ganho supera $1{,}65585\cdot10^{-156}$ e o quociente
  corrigido supera $6{,}41029\cdot10^{-157}$.

A prova do setor inteiro vem da **nova montagem independente**
`balanced-0` do §4. São idênticos cabeça, sondagens, parâmetros de
banda, fronteira, contabilidade inicial e mapa auxiliar. Nenhuma
dimensão nem precisão aumentou para corrigir essa direção. Não houve
tentativa de fatoração inconclusiva nas cinco montagens finais.

## 6. Extensão e alcance

Aplicando [UNIFORM_EXTENSION, §1](UNIFORM_EXTENSION.md) a $L=3{,}44$
com piso comum $2^{-536}$, podemos aumentar **a semilargura** em
$2^{-551}$, pois $7800\cdot 2\cdot 2^{-551}<2^{-537}$.
A prova usa o custo do resolvente direto e não extrapola os valores
das matrizes para contatos futuros.

Na geometria S37, o piso no espaço inteiro implica qualquer
compressão física de 1050 modos. A prova mais fina de
[S30_BRIDGE](S30_BRIDGE.md) inclui uma margem extra na cauda
$Q_{600}$ e uma compressão GL144. A equivalência com os recibos
históricos permanece uma obrigação independente. Veja
[OPEN_PREMISES](OPEN_PREMISES.md).
