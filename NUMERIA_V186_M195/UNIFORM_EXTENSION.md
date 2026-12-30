# M195 · Limite de uma extensão por projeções espectrais

**Resultado.** A condição com $t^2$ implica a cota ponderada da M194
em cada janela positiva. **Ela é falsa como regra global de extensão a
partir da M194.** O mesmo obstáculo vale para $t^{1+\epsilon}$ com
qualquer $\epsilon>0$ fixo, mesmo encurtando substancialmente o passo.
A regra com a cota ponderada isolada permanece aberta.

A prova usa dois resultados independentes. Uma absorção que distingue
as energias próximas do piso das demais mostra que a condição forte
obrigaria os pisos a decair devagar. Em sentido oposto, uma família
de testes da fórmula explícita impõe um limite superior muito menor
para os pisos possíveis, nas duas paridades. Nenhum dos argumentos
pressupõe RH. A refutação se refere ao controle proposto, **sem**
inferir que alguma janela tenha forma física negativa.

[RESOLVENT.md](RESOLVENT.md) prova uma extensão local mais forte que
a da M194 e demonstra por que a questão remanescente envolve os
autovalores que podem se aproximar de zero em largura finita.

## 1. Auditoria das duas condições

$L=2a$ é o comprimento do intervalo, $h$ o comprimento acrescentado
à direita e $D=L+1$. Usamos $A=A_L$ para o operador físico no
intervalo, $C=C_{L,h}$ para o cruzado da faixa nova para a antiga e
$\lambda(L)=\min\sigma(A_L)$. A definição, os domínios e as hipóteses de
inversão estão em [RESOLVENT, §§1–2](RESOLVENT.md).
Em toda esta seção, $\lambda(L)>0$. Seja $E$ a medida espectral de
$A$ e definam-se
$$
 P=E((0,1)),\qquad P_t=E((0,t]),\quad 0<t\le1.
$$
Para $h=h_0(L)=\exp(-48D^2)$, as duas propostas são
$$
 \begin{array}{ll}
 (\mathrm W)&\|P A^{-1/2} C\|^2\le4 D^2,\\
 (\mathrm S)&\|P_t C\|^2\le2 D^2 t^2,\qquad 0<t\le1.
 \end{array}
$$
O cálculo funcional e Tonelli nas medidas positivas
$\|E(d\mu) Cg\|^2$ dão uma identidade de operadores limitados,
$$
 C^* A^{-1}P C
   = C^*P C+\int_0^1 C^* P_t C\,\frac{dt}{t^2}.                 \tag{1}
$$
Com efeito, em $0<\mu<1$ o multiplicador é
$1+\int_\mu^1t^{-2}dt=1/\mu$. No átomo $\mu=1$ ambos os lados
valem zero. O valor de $P_t$ em $t=1$ não altera a integral.
O primeiro termo à direita tem norma no máximo $\|P_1 C\|^2$.
Logo sob (S) os dois termos custam no máximo $2 D^2$ cada um.
Na presença de um piso estritamente positivo não há singularidade
efetiva em $t=0$. Sem esse piso, é preciso verificar integrabilidade
e tratar o núcleo separadamente, como em RESOLVENT, §2.

Para o espectro restante, inclusive o átomo em 1, vale
$C^* A^{-1}(I-P) C\preceq C^* C$. Assim (W) controla a parte que
pode ter multiplicador maior que 1. Sozinha, (W) implica
$\|P_t C\|^2\le4D^2 t$ para $0<t<1$, pois
$P_t\preceq t A^{-1}P$. A implicação inversa com expoente 1
não é geral. Por exemplo, em dimensão $n$, tome
$A=\operatorname{diag}(2^{-j})_{j=1}^n$ e uma só coluna
$C_j=2^{-j/2}$. Então $\|P_t C\|^2\le2t$ mas
$\|A^{-1/2}C\|^2=n$. Somar normas escalares das projeções pode
perder a informação de direção. O critério exato de (1) testa a
soma dos Grams na mesma entrada $g$.

Um alvo intermediário suficiente que evita o expoente estritamente
maior que 1 é
$$
 \|P_t C\|^2\le 2D^2 t/(1+|\log t|)^2,\qquad 0<t\le1.
$$
A integral de $dt/[t(1+|\log t|)^2]$ vale 1. Essa nova hipótese
continua aberta e a refutação dos expoentes de potência abaixo
não a decide.

## 2. Passo sem acumulação e controles incondicionais

Retomamos [SYMBOL da M194](../NUMERIA_V186_M194/SYMBOL.md), §§2, 3 e 6.
Para $L\ge3{,}22$ e $0<h\le h_0(L)$, temos
$$
 \|C\|\le3D,\qquad A_h\succeq (\log(1/h)-7)I.                 \tag{2}
$$
Para conferir a primeira cota, os intervalos de saída das reflexões
aritméticas estão em $(\log q-h,\log q)$. A distância entre dois
logaritmos distintos é pelo menos o inverso do maior inteiro e excede
$h$. Com $n=\lfloor\exp(L+h)\rfloor$, a fatoração de $n!$ e
$\lfloor n/q\rfloor\ge n/(2q)$ dão
$$
 \sum_{q\le n} \Lambda(q)^2/q
 \le \log n\sum_{q\le n}\Lambda(q)/q\le 2\log^2 n\le 2D^2 .
$$
Há ortogonalidade das saídas, mesmo com contatos parciais. O custo
restante é no máximo $\pi/2+\sqrt{Lh}(1+2\cosh((L+h)/2))<\pi/2+1$.
Isso prova a primeira parte de (2). A segunda segue da energia de saltos
com deslocamentos $\ge h$ e do menor autovalor do polo na faixa, sem
deslocamentos primos internos. Na igualdade de contato o conjunto novo
tem medida nula. Não se usa continuidade em norma das translações.

Se $A_L\succeq\delta I$, $0<\delta\le1$, e (W) vale nesse $L$, o
Schur e Young com metade da energia antiga dão
$$
 A_{L+h_0}[f\oplus g]\ge
 \tfrac12\delta\|f\|^2 + (48D^2-7-2(4+9)D^2)\|g\|^2.
$$
O segundo coeficiente excede 1. As normas de (W) e (2) referem-se
ao **mesmo** cruzado, em projeções ortogonais no intervalo antigo.
Cada etapa conservaria metade do piso, sempre positivo após qualquer
número finito de etapas. A reserva não é uma constante positiva
uniforme em todas as larguras. A regra postula um novo controle de
projeção em cada etapa, independente da reserva remanescente.

Partindo de $L_0=33/10$, a sequência $L_{n+1}=L_n+h_0(L_n)$ diverge
para $+\infty$ por aritmética real, independentemente da positividade.
Se fosse limitada por $B$, todos os incrementos seriam pelo menos
$h_0(B)>0$. Apenas a conclusão espectral ao longo dessa sequência
depende de (W). Os limites de (2) são uniformes em compactos. O passo
independe do piso antigo. Isso evita acumulação em largura finita
**condicionalmente** ao controle do cruzado de baixa energia.

## 3. Consequência excessiva da condição forte

Suponha, para dedução por absurdo, que a janela inicial e todas as
seguintes com piso positivo satisfaçam (S). Fixe um piso declarado
$0<\delta\le1/2$, possivelmente muito menor que $\lambda(L)$.
Escreva $f=u+v$ com $u=P_{2\delta} f$. Por (S),
$\|P_{2\delta} C\|^2\le8D^2\delta^2$. No complemento a energia
é pelo menos $2\delta\|v\|^2$. Absorva o cruzado de $v$ com
metade de **sua** energia, gastando na faixa nova no máximo
$2(4+9)D^2\|g\|^2$ por (1)–(2). Fica
$$
 A_{L+h_0}[f\oplus g]\ge
 \delta(\|u\|^2+\|v\|^2)
 +2\Re\langle u,Cg\rangle +(22D^2-7)\|g\|^2 .
$$
Ainda há $21D^2$ para o cruzado de $u$ e sobra 1, pois $D^2>8$.
Portanto
$$
 \lambda(L+h_0)\ge\delta-\tfrac8{21}\delta^2.
$$
São dois custos distintos. No primeiro usamos um majorante para
a restrição alta, no segundo somente o bloco baixo. A mesma parcela
da forma positiva não é usada em duas absorções.

A [M194](../NUMERIA_V186_M194/PROOF.md) fornece o piso
$\delta_0=2^{-484}$. Como
$\delta-\frac8{21}\delta^2\ge\delta/(1+\delta)$ no intervalo
considerado, podemos tomar $\delta_n=1/(2^{484}+n)$.
Até cruzar qualquer $L\ge L_0$, o número de passos é no máximo
$1+L\exp(48(L+1)^2)$. Por restrição de suporte, resultaria
$$
 \lambda(L)\ge\frac{1}{2^{484}+1+L\exp(48(L+1)^2)}.             \tag{3}
$$
A conta usa (S) só nas larguras de partida efetivamente atingidas.

## 4. Majorante incondicional por funções de teste

Em cada paridade $p$, para **todo $L$ suficientemente grande**,
$$
 \boxed{\displaystyle\lambda_p(L)\le
                  \exp\!\left(-\frac{e^L}{32L}\right).}        \tag{4}
$$
Aqui $\lambda_p$ é o fundo espectral na janela centrada. Mostraremos
que há até um vetor unitário cujo **valor absoluto da forma** tem
essa cota. O enunciado não fixa o sinal da forma em geral.

Use $z_\rho=(\rho-1/2)/\mathrm i$, com $\rho$ zero não trivial,
$|\Im z_\rho|\le1/2$ e $\Re z_\rho=\Im\rho$. Pela equação funcional
e conjugação há simetrias $z\mapsto-z,\bar z$. Não há zero real não
trivial, pela positividade da eta em $(0,1)$. A demonstração da
[fórmula explícita em suporte limitado](../NUMERIA_V186_M194/EXTENSION.md)
usa os zeros nessas posições, com multiplicidade. Com
$F_f(z)=\int f(x)e^{\mathrm i zx}dx$,
$$
 A_L[f]=\sum_\rho F_f(z_\rho)\overline{F_f(\bar z_\rho)}.
$$
Usamos a contagem incondicional de Riemann–von Mangoldt
$$
 N(T)=\frac{T}{2\pi}(\log T-\log(2\pi)-1)+O(\log T)
$$
para $0<\Im\rho\le T$. Por diferença há $O(\log(2+T))$ zeros
em cada intervalo unitário de altura $T$.

Ponha $M=L-1$, $T=e^M$ e
$$
 K=\left\lfloor\frac{(M-1)T}{2\pi}\right\rfloor,\quad
 m=\lfloor T/(8M)\rfloor,\qquad b=4M/T .
$$
Então $K-N(T)=T\log(2\pi)/(2\pi)+O(\log T)>0$ para $L$ grande.
Seja $\phi$ a convolução do indicador centrado de comprimento
$M+1/2$ com $m$ caixas centradas de integral um e comprimento $b$.
Como $mb\le1/2$, a função é par, tem suporte em $[-L/2,L/2]$ e
vale 1 em $[-M/2,M/2]$. Com $\operatorname{sinc}(z)=\sin z/z$,
$$
 F_\phi(z)=F_{\mathbf1_{[-(M+1/2)/2,(M+1/2)/2]}}(z)
                   \operatorname{sinc}(bz/2)^m .
$$

Escolha $f=\phi\sum_{k=1}^K c_k u_k$, com $u_k(x)$ igual a
$\cos(2\pi kx/M)$ no par ou $\sin(2\pi kx/M)$ no ímpar.
Trabalhamos sobre $\mathbb C$. As condições $F_f(z_\rho)=0$
para as alturas positivas até $T$ são no máximo $N(T)$ equações
lineares complexas. Elas incluem, quando distintos, $z_\rho$ e
$\bar z_\rho$ na mesma metade de altura positiva. Os pontos
de altura negativa ficam anulados por paridade. Não se exige
anulação de derivadas em um zero múltiplo. Há solução com
$\sum |c_k|^2=1$ e, por ortogonalidade no miolo,
$\|f\|_2^2\ge M/2$. Em particular as restrições não anularam o
espaço inteiro. O teste pertence ao domínio de forma pelo decaimento
abaixo. Pode-se também aplicar a fórmula explícita por molificação
conforme a M194.

Para $y=|\Re z|>T$ e $|\Im z|\le1/2$, cada uma das frequências
deslocadas $w=z\pm2\pi k/M$ satisfaz
$$
 |\Re w|\ge y-T+T/M\ge y/M.
$$
Como $|\sin z|\le e^{|\Im z|}$,
$|\operatorname{sinc}(bw/2)|\le e^{b/4}T/(2y)$.
O módulo da transformada do primeiro indicador em $w$ é no máximo
$(M+1/2)e^{(M+1/2)/4}$. Somando os dois deslocamentos de cada seno
ou cosseno com coeficientes de módulo $1/2$, obtemos
$$
 |F_f(z)|\le \sqrt K\,(M+1/2)e^{L/4}2^{-m}(T/y)^m .
$$
Em $2^j T<|\Im\rho|\le2^{j+1}T$ há
$O(2^j T(\log T+j+1))$ zeros. A soma de $(T/y)^{2m}$ acima de
$T$ é $O(T\log T)$ uniformemente em $m\ge2$. Essa estimativa dá
convergência absoluta inclusive ao molificar. Aplicando a mesma
cota a $\bar z$,
$$
 \frac{|A_L[f]|}{\|f\|^2}
 \le O\!\left(\frac{K(M+1/2)^2}{M}
                     e^{L/2} T\log T\right)4^{-m}.
$$
O logaritmo do prefator é $O(L)$, enquanto
$m\log4\sim(\log4)/(8e)\cdot e^L/L$ e
$(\log4)/(8e)>1/32$. Isto prova (4). Para um piso diádico
$2^{-S(L)}$ em uma das paridades, a consequência necessária é
$S(L)\ge e^L/(32 L\log2)$ para $L$ grande.

As cotas (3) e (4) são incompatíveis. Logo não existe cadeia partindo
da M194 que mantenha (S) em todas as etapas com o passo de §2. A
contradição usa somente o piso já certificado da janela inicial, sem
supor que as janelas posteriores sejam positivas. Também não fornece
a primeira largura de falha de (S).

### Robustez quanto ao expoente, à constante e ao passo

Suponha que se proponha, sempre que a janela antiga é positiva,
$$
 \|P_t C_{L,h(L)}\|^2\le B(L)t^{1+\epsilon},\qquad
 0<t\le1,\qquad \epsilon>0\ \text{fixo}.
$$
Suponha $B\ge0$ e $b(L)=\max(0,\log(1/h(L)))$ localmente limitados,
com $B(L)+b(L)=o(e^L/L)$. Assim se incluem qualquer prefator
polinomial e mesmo os passos $\exp[-\exp(\alpha L)]$ para
$0<\alpha<1$. A conclusão a seguir pressupõe a regra para **todas**
as larguras positivas a partir de alguma base certificada, pois
encurtaremos o passo. Para larguras abaixo do início de uma regra
apenas assintótica seria necessário já dispor da positividade
até esse início.

Em qualquer passo menor a cota persiste por extensão por zero da
entrada de $C$. Por (1), o custo ponderado de baixa energia é no
máximo $B(L)(1+1/\epsilon)$. Tome
$$
 F(L)=b(L)+48D^2+4B(L)(1+1/\epsilon)+2^{3+\epsilon}B(L)+10,\qquad
 \tilde h(L)=e^{-F(L)}.
$$
Vale $\tilde h\le\min(h,h_0)$. A parte acima de $2\delta$ custa no
máximo $2(B(L)(1+1/\epsilon)+9D^2)$ pela mesma absorção de §3.
Da diagonal $F(L)-7$ sobram pelo menos $1+2^{3+\epsilon}B(L)$.
A parte até $2\delta$ custa na norma quadrada no máximo
$B(L)(2\delta)^{1+\epsilon}$. Reservando 1 no bloco novo resulta
piso $\delta'=\delta-\delta^{1+\epsilon}/4$ para $0<\delta\le1/2$.
Pelo teorema do valor médio,
$(\delta')^{-\epsilon}\le\delta^{-\epsilon}+C_\epsilon$,
pois $0\le\delta^\epsilon/4\le1/4$.

A função $\sup_{L_0\le s\le L} F(s)$ é $o(e^L/L)$, pela limitação em
compactos e pelo crescimento de $e^L/L$ para $L>1$.
O número de passos até $L$ é no máximo
$1+L\exp(\sup_{[L_0,L]}F)$. Isso imporia
$\log(1/\lambda(L))\le o(e^L/L)$, contradizendo (4).
Portanto o expoente $1+\epsilon$ não pode sustentar tal regra.
Se houvesse positividade em todas as larguras, haveria nesse regime
violações em larguras arbitrariamente grandes. Sem essa premissa,
já é impossível a regra universal desde uma janela positiva
certificada. Não se está afirmando que ela falhe em uma janela
específica ainda não calculada.

## 5. Até onde vale a condição forte na escala proposta

A impossibilidade global de (S) é compatível com certificados
incondicionais da mesma condição em uma faixa limitada.
Para $3{,}22\le L\le3{,}38$ escreva $x=48(L+1)^2$ e $h=e^{-x}$.
O [controle de borda](RESOLVENT.md), equações (3) e (9), fornece
para $A_L\succeq 2^{-S}I$
$$
 \begin{aligned}
 \|P_t C\|^2&\le U(x)=e^{-x}(45\sqrt{8(1+x)}+600)^2
         &&(0<t\le2^{-7}),\\
 \|P_t C\|^2&\le V(x)=2^{86}e^{-x}(28+x/2)^2
         &&(0<t\le1).
 \end{aligned}
$$
Aqui $L+h<3{,}39$. As funções são decrescentes para $x\ge850$.
Se $t<2^{-S}$, $P_t=0$. Portanto basta testar
$$
 \frac{2^{2S} U(x)}{2(L+1)^2}<1,\qquad
 \frac{2^{14} V(x)}{2(L+1)^2}<1
$$
no início de cada intervalo da tabela. A segunda razão cobre
$t\ge2^{-7}$. Esse procedimento abrange os saltos da projeção e
o átomo em 1. A função [uniform195.audit](uniform195.py) verifica
ambas as razões em Arb e devolve extremos superiores diádicos.

| Intervalo de largura total $L$ | Maior expoente $S$ usado nesta implicação para (S) |
|---|---:|
| $[3{,}22,3{,}38]$ | 607 |
| $[3{,}30,3{,}38]$ | 630 |
| $[3{,}36,3{,}38]$ | 648 |
| $L=3{,}38$ | 654 |

A tabela dá condições suficientes **na largura que já possua o piso**.
O controle mais fraco (W) vale na primeira faixa quando $S\le1100$,
pela segunda estimativa e $2^{1100}V(x)<4(L+1)^2$. A M194 por si
só fornece $S=484$ em $[3{,}22,3{,}30]$, portanto nessa faixa
(S) e (W) estão provadas. Também se pode usar a extensão local de
RESOLVENT e os pisos efetivamente aprovados nos dois setores da M195.
Um piso apenas sobre um subespaço restrito não habilita essa dedução.

O cálculo dirigido usa 320 bits, testa os inteiros exatos pertinentes
a cada cobertura e grava limites exteriores de 96 bits como pares
de mantissa e expoente binário. Não há amostragem em $t$ ou em $L$.
O campo que indica refutação **global** de (S) se refere à demonstração
dos §§3–4, não a uma localização aritmética do primeiro contraexemplo.

## 6. Continuidade, primeiro zero e obstáculo exato

Para esclarecer o que falta a (W), considere novamente todas as
larguras finitas e o passo $h_0(L)$ do §1. Valem as seguintes
propriedades incondicionais.

**Continuidade e monotonicidade estrita.** Em qualquer compacto
de larguras, todos os vetores estendidos por zero podem ser vistos
na mesma janela maior. A forma da janela maior se restringe
exatamente à das menores, pois cada autocorrelação para deslocamento
maior ou igual à largura do suporte é nula. Para $L_j\to L>0$,
funções suaves compactamente suportadas no interior de $(0,L)$ são
admissíveis em $(0,L_j)$ eventualmente. São densas na norma de forma,
por uma dilatação para dentro em torno do centro e posterior
molificação, como em [EXTENSION da M194](../NUMERIA_V186_M194/EXTENSION.md).
Segue $\limsup\lambda(L_j)\le\lambda(L)$.
Para a desigualdade oposta, escolha autovetores unitários para o
fundo ao longo de uma subsequência que atinge o limite inferior.
As energias são limitadas na janela maior. Pela imersão compacta,
há uma subsequência convergente em $L^2$, cujo limite unitário é
suportado em $[0,L]$. A semicontinuidade inferior da forma fechada
dá a desigualdade oposta e mostra que esse limite minimiza a forma.

Se o fundo fosse igual em $L<L'$, todas as translações internas de
um minimizador da janela menor seriam minimizadoras na maior. Pelo
teorema espectral pertenceriam ao mesmo autoespaço. Translações
distintas de uma função de suporte compacto não nula são linearmente
independentes em cada subconjunto finito. A transformada de Fourier
de uma relação daria um polinômio exponencial nulo num intervalo onde
a transformada da função não é zero. Derivando e usando Vandermonde,
todos os coeficientes seriam zero. Isso contradiz a multiplicidade
finita na janela maior. Logo $\lambda$ é estritamente decrescente.

**O acoplamento do autovetor do fundo não desaparece em largura
finita.** Em cada $L$ escolha $u_L$ unitário no autoespaço do
fundo e com paridade definida em torno do centro. Tal escolha é
possível mesmo se houver multiplicidade, pois a reflexão comuta com
o operador e suas duas projeções ortogonais somam a identidade.
Se $C^*u_L=0$ na faixa direita de comprimento $h_0(L)$, por
reflexão o cruzado à esquerda também é zero para o mesmo vetor.
Ao estender $u_L$ por zero dos dois lados, ele continua autovetor de
autovalor $\lambda(L)$ em $[-h_0(L),L+h_0(L)]$. Isso se vê nas três
equações dos blocos. O domínio de operador se decompõe conforme
RESOLVENT, §1, aplicado duas vezes.

Translade agora esse intervalo com seu autovetor por qualquer
$s\in[0,h_0(L)]$. O suporte $[s,L+s]$ está contido na janela
fixa $[0,L+h_0(L)]$, que por sua vez está contida no intervalo
maior transladado. Restringindo a equação fraca a funções teste
da janela fixa e usando a identidade por extensão por zero,
cada translação é autovetor na mesma janela fixa para o mesmo
autovalor. Isso contradiz novamente a multiplicidade finita.
Este argumento não supõe que o autovalor continue sendo o menor
na janela aumentada.

De fato, para cada compacto $[L_0,B]$ há $c_B>0$ tal que
$\|C_{L,h_0(L)}^*u_L\|\ge c_B$ para **todas** essas escolhas de
paridade. Caso contrário, passe a uma subsequência de larguras
convergentes e de paridade fixa. A compactação acima fornece limite
unitário no autoespaço do fundo, com a mesma paridade por continuidade
forte das translações. Nas coordenadas de distância $u$ até a junção,
os vetores refletidos e estendidos por zero a $[0,B]$ convergem
em $L^2$. O cruzado adjunto é a aplicação do único operador
limitado $C_{B,h_0(L_0)}^*$ nessas coordenadas, seguida pelo corte
a $[0,h_0(L)]$. Os saltos extras recaem fora do suporte antigo ou
da saída cortada. O corte varia fortemente continuamente, inclusive
nos contatos aritméticos. O limite teria acoplamento nulo, impossível.

**Consequência.** Se existir largura finita $L_*>L_0$ com
$\lambda(L_*)=0$, ela é única, e para $L<L_*$ próximo dela
$$
 \frac{c_{L_*}^2}{\lambda(L)}
 \le \|P A_L^{-1/2} C_{L,h_0(L)}\|^2
 \le \frac{9(L+1)^2}{\lambda(L)} .                            \tag{5}
$$
À esquerda testamos o adjunto em $u_L$ com $\lambda(L)<1$.
Portanto nem sequer uma limitação em cada compacto, uniforme sobre
os pontos desse compacto onde $A_L$ é positivo, sobreviveria a um
primeiro zero. Em sentido inverso, se todas as janelas são positivas,
a continuidade fornece em cada compacto um piso positivo, e daí a
limitação local da resposta ponderada.

A ausência de primeiro zero finito desde a base positiva equivale
à positividade em todas as janelas. A [redução da M194](../NUMERIA_V186_M194/EXTENSION.md)
pela fórmula explícita prova que esta propriedade equivale a RH,
inclusive para pisos estritos em cada janela limitada. Logo a
**mera limitação em compactos** descrita acima já é equivalente a RH.
Isto não prova que a constante prescrita em (W) decorra de RH.
A cota (5) também explica por que uma regularização independente
apenas do piso declarado, como a de RESOLVENT, pode ser útil
localmente sem resolver por si o obstáculo global.
