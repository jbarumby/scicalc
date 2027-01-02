# Resolvente direto da faixa e termo de baixa energia

Escreva $L=2a$ para o comprimento da janela antiga, $h$ para o
incremento no comprimento e $x=\log(1/h)$. Denote o acoplamento da
faixa nova à antiga por $C$. Há três conclusões distintas.

* Para **qualquer $L$ fixo com $A_L$ estritamente positivo**,
  $$
  \lim_{h\downarrow0} x\,\|C^*A_L^{-1} C\|=
    \frac{\pi^2}4+\sum_{\log q\le L}\frac{\Lambda(q)^2}{q}. \tag{1}
  $$
  A igualdade no corte é intencional. Aqui $\Lambda$ é a função
  de von Mangoldt. O limite não é afirmado uniforme em $L$.
* Para $3{,}22\le L\le3{,}44$, $A_L\succeq2^{-600}I$ e $x\ge850$,
  $$
    \|C^*A_L^{-1} C\|<8{,}4/x. \tag{2}
  $$
  Os certificados de janela inteira especificam onde a premissa
  de piso está satisfeita. A desigualdade vale também para a
  contribuição de qualquer projeção espectral do operador antigo.
* Para larguras gerais, uma normalização por energia reduz o problema
  global a um único Gram ponderado de dimensão finita por largura.
  [UNIFORM_EXTENSION](UNIFORM_EXTENSION.md) dá a condição ainda
  necessária ao nosso argumento de prolongamento e uma estimativa
  de passo já provada no intervalo de (2).

## 1. Operador físico, bloco adjacente e símbolos

No espaço complexo $H_L=L^2(0,L)$, denote a extensão por zero por
$J$ e a transformada por $\widehat u(\xi)=\int_0^L u(y)e^{i\xi y}\,dy$.
Adotamos o domínio de forma $\mathcal D_L$ de energia
$\int \log(2+|\xi|)|\widehat u(\xi)|^2 d\xi<\infty$. Ponha
$$
 \alpha(\xi)=\Re\psi(1/4+i\xi/2)-\log\pi,\quad
 G(t)=e^{-t/2}/(1-e^{-2t}),\quad \alpha_0=\alpha(0).
$$
Pela série da digama, Tonelli e Plancherel,
$$
 E_L[u]=\int_0^\infty G(t)\|Ju(\cdot+t)-Ju\|^2dt,\quad
 m(\xi)=\alpha(\xi)-\alpha_0\ge\max(0,\log(2|\xi|)).
$$
Aqui $m$ é o multiplicador antes da restrição. A dedução está em
[SYMBOL, §1](../NUMERIA_V186_M194/SYMBOL.md).
Escrevemos $T$ para a soma das translações por $d_i=\pm\log q$
de peso $\kappa_i=\Lambda(q)/\sqrt q$ para as potências primas
de logaritmo menor que $L$, e $\Pi$ para o núcleo $2\cosh((u-v)/2)$.
A forma física define
$A_L=\alpha_0 I+E_L-T+\Pi$ com domínio de operador $\operatorname{Dom}E_L$.
A forma é fechada, a perturbação é limitada em cada janela e a imersão
de $\mathcal D_L$ é compacta pelo corte de Fourier. A reflexão comuta
com o operador. Na variável de distância $u$ à junção,
$$
 (Cg)(L-u)=\int_0^h [2\cosh((u+v)/2)-G(u+v)]g(v)\,dv
 -\sum_{0<d_i<L+h}\kappa_i\mathbf1_{0<d_i-u<h}g(d_i-u).
$$
A lista na soma é a da união. A orientação inversa aparece em $C^*$.
O núcleo singular é dominado por $1+1/(2(u+v))$. A desigualdade de
Carleman limita a parcela singular em norma por $\pi/2$.
O domínio da união é a soma direta dos domínios de forma e o cruzado é
limitado em $L^2$. Isso segue por truncamento dos saltos e convergência
absoluta no cruzado, como em [M195, RESOLVENT, §1](../NUMERIA_V186_M195/RESOLVENT.md).
Por perturbação limitada também se somam os domínios de operador.

## 2. A constante exata para uma largura fixa

Escreva $b(L)$ para o lado direito de (1). Fixe $L$ positivo
com $\lambda(L)=\min\sigma(A_L)>0$. Para $h$ suficientemente
pequeno, os intervalos de saída das translações ativas são disjuntos
e têm comprimento $h$. O contato com $d_i=L$ contribui por inteiro,
enquanto o primeiro deslocamento estritamente maior que $L$ ainda
não aparece. Corte a saída de $1/(2(u+v))$ a $u<r$ com
$0<r<\min(L,\log 2)/2$. Essa saída é ortogonal a todas as
translações. O restante é Hilbert–Schmidt de norma $O_L(\sqrt h)$
para $r$ assim fixado. Portanto
$\limsup\|C\|^2\le b(L)$.

Para $g$ unitário, Fubini e Cauchy–Schwarz na faixa dão
$\|Cg\|_1\ll_L\sqrt h(1+x)$, integrando o núcleo de Carleman primeiro
em $u$. Com $U=e^x/x^4$, a massa de Fourier de $Cg$ em $|\xi|\le U$
é $O_L(x^{-2})$ em medida $d\xi/(2\pi)$.
Se $A_L\succeq E_L-K_L I$ e $0<\epsilon<1$, então
$A_L\succeq\epsilon\lambda(L)I+(1-\epsilon)(E_L-K_L I)$.
Esse último majorante de custo inverso isoladamente poderia ter
denominador negativo nas baixas frequências. Para evitar isso, escreva
$A_L=\Gamma-K$ com $\Gamma=E_L+I$, $K$ limitado. Para a inversa
de $\Gamma$, o supremo variacional seguido de Plancherel dá
$$
 \langle f,\Gamma^{-1} f\rangle
 \le\int_{\mathbb R} \frac{|\widehat f(\xi)|^2}{1+m(\xi)}\frac{d\xi}{2\pi}.
$$
Na banda complementar o denominador é pelo menos $x-4\log x$ para
$x$ grande. Assim $\limsup x\|C^*\Gamma^{-1}C\|\le b(L)$.

Para justificar a passagem de $\Gamma$ para $A_L$, defina
$H=\Gamma^{-1/2}K\Gamma^{-1/2}$, compacto e autoadjunto.
$I-H$ tem piso positivo. De fato a forma é não negativa por
congruência, e um vetor nulo daria um vetor nulo de $A_L$.
O ponto 1 não pode ser acumulação de autovalores de $H$. A inversa
em formas dá $A_L^{-1}=\Gamma^{-1/2}(I-H)^{-1}\Gamma^{-1/2}$.
Os operadores $Z_h=\sqrt{x}\,\Gamma^{-1/2}C$ têm normas limitadas.
Para todo $u$ fixo, $Z_h^*u\to0$ em norma. Basta verificar num
conjunto denso, os $u=\Gamma^{1/2}v$ com $v$ suave de suporte
interior, usando $\sqrt{x}\|Cg\|_1\|v\|_\infty=o(1)$.
A densidade de tais $v$ no domínio de forma segue por dilatação
para dentro e molificação. Como $(I-H)^{-1}-I$ é compacto,
aproximação em norma por posto finito mostra que
$\|Z_h^*((I-H)^{-1}-I)Z_h\|\to0$. Esta passagem não quantifica
uma distância uniforme entre o espectro de $H$ e 1.

Para o sentido oposto escolha $g\in C_c^\infty(0,1)$ unitário e
$g_h(v)=h^{-1/2}g(v/h)$. Use como teste $f_h$ a soma das saídas
aritméticas exatas e da saída de $-1/(2(u+v))$ cortada a $u<Rh$,
com $R>1$ fixo. Para $h$ pequeno são peças disjuntas, cada qual uma
translação ou reflexão de um perfil fixo escalado a $h$ e normalizado
por $h^{-1/2}$. Logo
$$
 \|f_h\|^2=b_g(R)=\sum_{\log q\le L}\kappa_q^2+
  \frac14\int_0^R\left|\int_0^1\frac{g(t)}{s+t}dt\right|^2ds,
 \qquad \langle f_h,Cg_h\rangle=b_g(R)+o(1).
$$
A última igualdade usa o erro regular de norma $O_L(\sqrt h)$,
inclusive na vizinhança das translações. Os perfis são limitados e
de variação limitada. A substituição $\zeta=h\xi$ em Plancherel,
$|\alpha(\xi)-x|\le C+|\log|\zeta||+\log(2+|\zeta|)$ nessa
variável, e o majorante $O_{g,R,L}(\min(1,|\zeta|^{-2}))$ para o
quadrado da soma das transformadas de perfil dão
$A_L[f_h]=x b_g(R)+O_{g,R,L}(1)$. As fases das translações não
afetam a majorante e as perturbações são limitadas para $L$ fixo.
A otimização escalar usando $f_h$ prova
$\liminf x\|C^*A_L^{-1}C\|\ge b_g(R)$.

A norma de Carleman de $(0,1)$ para a semirreta inteira é $\pi$.
A mudança isométrica $t=e^s$ transforma o operador em convolução
com $1/(2\cosh(s/2))$, de integral $\pi$. Indicadores normalizados
de intervalos de comprimento crescente à esquerda de zero atingem
a norma no limite, por integração das autocorrelações triangulares.
Aproximação suave e $R\to\infty$ concluem (1).
O mesmo argumento e $A_h\succeq(x-7)I$ dão
$$
 \lim_{h\downarrow0}x^2\|A_h^{-1/2} C^*A_L^{-1}C A_h^{-1/2}\|=b(L),
$$
pois para o teste inferior $A_h[g_h]=x+O_g(1)$. A soma em $b(L)$
é no máximo $2L^2$ pela fatoração de $\lfloor e^L\rfloor!$
usada na M195 e é assintótica a $L^2/2$ por somação parcial e o
teorema dos números primos. As potências de expoente maior que um
contribuem $O(1)$. Este controle polinomial do **coeficiente limite**
não permite trocar os limites em $L$ e $h$.

## 3. Um resíduo localizado para estimativas efetivas

Provaremos as estimativas uniformes desta seção e das seguintes para
$3{,}22\le L$, $L+h\le B=3{,}45$, $x\ge256$.
Escreva $A=A_L-\nu I$, $\nu\le\mu=2^{-8}$. Só inverteremos $A$ quando
ele tiver piso positivo. A nova escolha de $\Gamma$ separa um núcleo
limitado em vez de reter em $K$ translações singulares. Ponha
$a_0=2^{-13}$,
$$
 G_c(s)=\begin{cases}1/(2a_0)&0<s<a_0,\\G(s)&s\ge a_0,\end{cases}
 \qquad G_<(s)=G(s)-G_c(s).
$$
Temos $G_<\ge0$ pois $G(s)=e^{s/2}/(2\sinh s)\ge1/(2s)$ até $a_0$,
por exemplo por $\sinh(s)/s\le\cosh(s)\le e^{s^2/2}$ para $s\le1$.
Seja $E_<$ a energia de saltos com esse núcleo. Defina
$$
\begin{aligned}
 D&=\alpha_0-\mu+1+2\operatorname{atanh}(e^{-a_0/2})
                         +2\arctan(e^{-a_0/2}),\\
 \Gamma_0&=(D+\mu-\nu)I+E_<,\qquad \Gamma=\Gamma_0-T,\\
 k(s)&=\mathbf1_{|s|\le B}(G_c(|s|)-2\cosh(s/2)),\qquad
 K=\text{convolução comprimida por }k .
\end{aligned}
$$
O valor pontual em zero é irrelevante. Expandindo os saltos de
$G_c$ resulta $A=\Gamma-K$, pois $2\int_0^\infty G_c=D-\alpha_0+\mu$.
As três realizações têm o mesmo domínio de operador por perturbação
limitada. O §4 dá $\Gamma\succeq\tfrac12 I+E_<$ sem hipótese sobre $A$.

Tome a proposta $X=\Gamma^{-1}C$, com resíduo $J= C-AX=K\Gamma^{-1}C$.
A identidade de [Douglas, §3](DOUGLAS_FACTORIZATION.md) dá
$$
 \boxed{ C^* A^{-1} C =
 C^*\Gamma^{-1} C+X^*KX+J^* A^{-1}J .} \tag{3}
$$
O último termo é positivo. O termo do meio tem sinal variável.
Cada parcela ocorre uma só vez. Este é um controle variacional
com parte direta explícita e uma resposta sobre a imagem suavizada.

## 4. Controle espacial de $\Gamma$ e do cruzado regularizado

Os cálculos em [weighted196.py](weighted196.py) usam Arb a 320 bits
e desigualdades inteiras. Para $y\in[0,B]$, $I(y)$ contém os
deslocamentos $d_i=\pm\log q$ com $y+d_i\in[0,B]$. Há 34 sentidos
possíveis até 31. Seja $H=|k|$ e ponha
$$
 P_0(s)=2\cosh(s/2)\mathbf1_{|s|\le B},\qquad
 V(s)=\frac{\mathbf1_{|s|\le1/4}}{2\max(a_0,|s|)}.
$$
Temos $H\le\max(P_0,V)$. Basta usar $G(s)\le1+1/(2s)$ e $P_0\ge2$
no suporte. Ponha $m_0=1+\log(1/(4a_0))=\|V\|_1$,
$N_2=4(B+\sinh B)$, $R^2=N_2+1/a_0<91^2$ e
$Z=N_2+4\cosh(B/2)m_0$. Logo $\|H\|_2^2\le R^2$ e
$$
 \left\|\sum_{i\in I(y)}\kappa_i H(\cdot+d_i)\right\|_2^2
 \le b(y)^2 :=
 R^2\sum_{i\in I(y)}\kappa_i^2+
 Z\Big(\sum_{i\in I(y)}\kappa_i\Big)^2+
 m_0\sum_{0<|d_i-d_j|<1/2}\frac{2\kappa_i\kappa_j}{|d_i-d_j|}.
$$
A última soma permite todos os pares ordenados. Para verificar,
use $H\le P_0+V$ nos termos distintos. Em cada produto $V V'$
de centros separados por $r$, pelo menos um dos fatores é $\le1/r$.
Integre $(V+V')/r$. Os demais produtos custam no máximo $Z$ por par.

Usamos uma função $W$ linear por partes em 8192 células uniformes em
$[0,B]$, com valores nodais positivos em unidades de $1/4096$.
Seja $\mathcal L=6144\cdot8192/(4096 B)$ e
$e=\mathcal L(a_0/2+a_0^2)$. O certificado dá
$$
 72<W<165,\quad \operatorname{Lip}(W)\le\mathcal L,\quad
 D W(y)\ge (T_B W)(y)+b(y)+e,\quad T_B W\le(D-1/2)W . \tag{4}
$$
Eis o argumento que cobre as células inteiras. Para cada nó $i$ e
deslocamento com parte inteira $j=\lfloor8192d_i/B\rfloor$
(o índice do deslocamento aqui é independente do índice do nó),
considere os dois intervalos adjacentes ao nó. Há interseção possível
com a janela só para $-1\le i+j\le8192$. O máximo dos valores nos
nós válidos entre $i+j-1$ e $i+j+2$ majora o peso deslocado nesses
intervalos. Para o nó arredondam-se $\kappa_i$ para cima e $D$ para
baixo na malha $2^{-24}$. A raiz quadrada inteira superior na carga
inclui $b(y)$ e a parcela de inclinação é somada por cima.
O laço final revê as desigualdades em inteiros sem depender da
convergência da proposta. Em cada célula ambos os nós fornecem
majorantes, logo qualquer combinação convexa também fornece.
A última desigualdade em (4) usa a carga inteira maior que metade
do valor nodal. Por Schur com peso $W$, $\|T\|\le D-1/2$ para toda
janela menor. Isso demonstra o piso de $\Gamma$.

Para $\|u\|\le1$, ponha $v=\Gamma^{-1}Ku$. Desejamos controlar
$T|v|$ sem perder a orientação espacial dos deslocamentos.
Pela dominação do semigrupo de saltos da
[M195, §3](../NUMERIA_V186_M195/RESOLVENT.md), com $U_t$ o semigrupo
livre de $G_<$, temos
$$
 |e^{-t\Gamma_0} K u|\le
 e^{-tD} H*(U_t |u_{\rm ext}|).
$$
Aqui $|u_{\rm ext}|$ significa o módulo da extensão por zero de $u$,
sem aplicação do resíduo de (3). A dominação segue da positividade
e comutação das convoluções na reta. A função dentro da convolução
tem norma $L^2\le1$. Avaliar nos deslocamentos efetivos de um mesmo
$y$, aplicar Cauchy–Schwarz e integrar em $t$ dá
$T|\Gamma_0^{-1}Ku|\le b/D$.

O inverso de $\Gamma_0$ preserva a ordem. Em $[0,L]$,
$\Gamma_0 W\ge DW-e$, pois saltos que saem da janela são favoráveis
e $2\int_0^{a_0}sG_<(s)ds\le a_0/2+a_0^2$.
Escreva $V_0=W-e/D$. Então
$T\Gamma_0^{-1}V_0+b/D\le (TW+b)/D\le V_0$ por (4).
Por outro lado $T|v|\le T\Gamma_0^{-1}T|v|+b/D$.
A norma de $T\Gamma_0^{-1}$ é menor que 1, logo pela série positiva
do resolvente
$$
 T|v|\le V_0\le165. \tag{5}
$$
Todas as afirmações de ordem são quase em toda parte. Os pesos
limitados de variação limitada estendidos por zero estão no domínio
do operador de saltos porque sua diferença de translação tem norma
$L^2$ de ordem $O(\sqrt s)$.

## 5. Barreira com correção de borda

Ponha $b_*=\min(y,L-y)$, $\phi=\min(2,b_*/a_0)$,
$d=D-1/2$ e $w=\sqrt{d/(d+\log_+(a_0/b_*))}$.
Na convolução por $K$ a metade do intervalo voltada para a borda
mais próxima tem comprimento $b_*$. Pela estimativa $H^2\le P_0^2+V^2$,
$$
 |Ku(y)|\le65+16\phi(y).
$$
Com efeito a norma quadrada é limitada por
$N_2+1/(2a_0)+b_* /(4a_0^2)$ até $2a_0$ e por $R^2$ depois.
Além disso $\Gamma_0\phi\ge D\phi-(1/4+a_0/2)$, pois só um lado
pode aumentar o valor de $\phi$ e
$\int_0^{a_0}sG_<(s)ds\le a_0/4+a_0^2/2$.

A barreira de M195, §5, com parâmetro $d$ dá para o núcleo
**sem** a subtração $1/(2a_0)$ nos saltos curtos
$$
 (dI+E_{G\mathbf1_{(0,a_0)}})w
 \ge d-\beta,\qquad \beta=2a_0+(1+a_0)/(2d).
$$
De fato em $0<y<a_0$ os saltos até $y$ custam no máximo
$(1+a_0)/(4d)$ usando $w'(s)\le1/(2ds)$.
Acima de $y$ troque $G$ por $1/(2s)$ ao custo de $2a_0$
e $w(y+s)$ por $w(s)$ ao custo de $1/(4d)$. Sobra a identidade
$(d+\log(a_0/y))w(y)-\frac12\int_y^{a_0}w(s)ds/s=d$.
Onde $w=1$ os saltos são favoráveis. Para $G_<$ a correção custa
no máximo $w(y)/2$ na camada $b_*<a_0$, pois o vizinho interior
tem valor pelo menos $w(y)$. Ela é paga por $D-d$. No restante,
aplique diretamente a favorabilidade de $G_<$. Assim
$\Gamma_0 w\ge d-\beta$.
Como $33(d-\beta)>165+65+(16/D)(1/4+a_0/2)$, (5) e a equação de $v$ dão
$$
 |v|\le 33w+(16/D)\phi .
$$

Para $0<s<h\le e^{-256}$, integre contra o cruzado adjunto.
A soma majorante inclui os contatos da união até $B$.
A parte regular custa no máximo
$(33+32/D)(B+4\sinh(B/2)+\sum_{0<d_i\le B}\kappa_i+\tfrac12\log(B/a_0))$.
No kernel $1/(2(s+y))$ até $a_0$ a rampa custa $8/D$.
Para $w$ separe $y<s$, com custo $33/2$, e integre em $s\le y\le a_0$,
com custo no máximo $33\sqrt{d\log(1/s)}$. Portanto
$|C^*v(s)|\le1200+88\sqrt{\log(1/s)}$.
Minkowski e a integração da função logarítmica dão
$$
 \boxed{\|J\|=\|C^*\Gamma^{-1}K\|
 \le U(x)=e^{-x/2}\big(88\sqrt{1+x}+1200\big).} \tag{6}
$$
A prova de (6) não usa o menor autovalor de $A$.

## 6. Estimativa quantitativa do custo direto

Os intervalos de saída das translações são disjuntos pela separação
$1/32$. A parcela de Carleman com saída $u<1/2$ é ortogonal a
essas saídas. Usando $|G(s)-1/(2s)|\le1$,
$$
 \|C\|\le
 \sqrt{\pi^2/4+\sum_{0<d_i\le B}\kappa_i^2}+
 \sqrt{Bh}(2+2\cosh(B/2))<2{,}8 .
$$
Além disso $\|Cg\|_1\le\sqrt h(31+x/2)$ para $\|g\|=1$, como
na integração do §5 com a função constante no lugar de $v$.
De fato a parte regular ali custa menos de 30. O termo singular
integrado em $u$ custa até $\frac12\log(1/s)$ para cada $s\in(0,h)$.
Como $\|\frac12\log(h/s)\|_{L^2(0,h)}=\sqrt{h/2}$, Cauchy–Schwarz
dá a cota declarada.
O multiplicador da energia de saltos curtos domina
$m(\xi)-4\int_0^\infty G_c\ge\log(2|\xi|)-27$.
Por (4), $\Gamma\succeq I/2+E_<$.
Separe a massa de Fourier em $e^x/x^4$ e use o supremo variacional
como no §2. Isso dá, para $p=\|C^*\Gamma^{-1}C\|$,
$$
 xp\le p_0(x)=
 \frac{2(31/x+1/2)^2}{\pi x}
 +\frac{2{,}8^2}{1-(4\log x+27)/x}.
$$
O termo do meio de (3) tem norma $\le\sqrt{2p}U(x)$.
Os majorantes $p_0(x)$, $\sqrt{20x}U(x)$ e $xU(x)^2$ são
decrescentes para $x\ge256$ por diferenciação. A verificação Arb
em 256 dá $p_0(x)+\sqrt{20x}U(x)<10$.
Portanto, para $A\succ0$,
$$
 0\preceq C^* A^{-1} C\preceq
 \frac{10}{x}I+J^* A^{-1}J. \tag{7}
$$
Somente o último termo ainda exige controle das quase singularidades.
Em particular, quando $A\succeq2^{-600}I$, o teste em 850 dá
$p_0+\sqrt{20x}U+2^{600}xU^2<8{,}4$ para $x\ge850$, provando (2).
O [teste global](UNIFORM_EXTENSION.md) evita a substituição do último
termo por um custo que dependa só do piso.
