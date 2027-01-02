# M196 · Obstrução espectral e resposta de borda

Escrevemos $L=2a$, $A_L$ para a realização física em $L^2(0,L)$,
$\lambda(L)$ para o menor autovalor e $\lambda_p(L)$ para o mínimo
na paridade $p$ em torno do centro. A reflexão comuta com a forma,
$\lambda=\min_p\lambda_p$. O bloco $C=C_{L,h}$ aplica a faixa nova
à antiga. Usamos os domínios e as normas de
[RESOLVENT da M195, §1](../NUMERIA_V186_M195/RESOLVENT.md).
O limite superior a seguir é incondicional, inclusive se houver
zeros fora da reta crítica.

## 1. Até onde pode ir um piso positivo

Para cada paridade, quando $L\to\infty$,
$$
 \boxed{\lambda_p(L)\le\exp\big(-4e\,e^L+O(L^2)\big).}         \tag{1}
$$
Mais precisamente, existe um teste unitário nessa paridade cujo
valor **absoluto** da forma tem esse majorante. Isto fortalece a
estimativa $\exp(-e^L/(32L))$ do
[§4 da M195](../NUMERIA_V186_M195/UNIFORM_EXTENSION.md).
Não se deduz uma direção física negativa.

### Anulação usando funções de tipo exponencial

Trabalhe no intervalo centrado $[-L/2,L/2]$. Para os zeros não
triviais $\rho$ escreva $z_\rho=(\rho-1/2)/i$. Usamos a
[fórmula explícita da M194](../NUMERIA_V186_M194/EXTENSION.md)
com $F(z)=\int f(x)e^{izx}\,dx$,
$$
 A_L[f]=\sum_\rho F(z_\rho)\overline{F(\bar z_\rho)}.
$$
Fora da reta crítica os fatores de cada termo podem ser diferentes.
A conjugação e a equação funcional preservam o multiconjunto de
pontos por $z\mapsto\bar z$ e $z\mapsto-z$. Não há zero não trivial
no eixo real de $\rho$, pela série alternada da eta.

Ponha $T_*=2\pi e^{L+1}$, $T=T_*-L^2$ e $K=N(T)$. Enumere com
multiplicidades os $\nu_j=z_{\rho_j}=\gamma_j+i\eta_j$ com
$0<\gamma_j\le T$ em ordem crescente de $\gamma_j$. Temos
$|\eta_j|\le1/2$. Ponha $\Omega_j=2\pi j/L$. Por Riemann–von Mangoldt,
$$
 N(s)=\frac{s}{2\pi}\big(\log(s/(2\pi))-1\big)+O(\log(2+s)).
$$
Para todo $L$ suficientemente grande,
$\Omega_j\le\gamma_j$ para $1\le j\le K$, e $\Omega_{K+1}<T-1$.
De fato, $sL/(2\pi)-N(s)$ tem termo principal
$s\log(T_*/s)/(2\pi)$. Entre a primeira ordenada positiva e
$\sqrt{T_*}$ este domina o erro uniformemente, pois é
$\gg sL$. Entre $\sqrt{T_*}$ e $T$ o mínimo do termo principal
côncavo está em um extremo e é pelo menos $(1+o(1))L^2/(2\pi)$.
Isso também deixa folga para $\Omega_{K+1}$.

Escolha, usando $\operatorname{sinc}u=\sin(u)/u$ prolongada em zero,
$$
 \begin{aligned}
 F_0(z)&=\operatorname{sinc}(Lz/2)
       \prod_{j=1}^K\frac{1-z^2/\nu_j^2}{1-z^2/\Omega_j^2},\\
 F_1(z)&=\frac{zF_0(z)}{1-z^2/\Omega_{K+1}^2}.
 \end{aligned}
$$
Os aparentes polos são cancelados pelos zeros da sinc, inclusive em
caso de coincidência com algum $\nu_j$. As funções são inteiras,
de tipo no máximo $L/2$, e na reta real decaem como
$O_L((1+|z|)^{-1})$ ou melhor. Pelo teorema de Paley–Wiener em $L^2$
são transformadas de funções $f_0,f_1$ suportadas no intervalo
centrado, de paridades 0 e 1 e energia logarítmica finita.
Também se pode ver o suporte decompondo o fator racional que multiplica
$\sin(Lz/2)$ em frações simples nos pontos $0,\pm\Omega_j$,
cada termo sendo múltiplo de uma sinc transladada em frequência.
Como $F_0(0)=F_1'(0)=1$, Cauchy–Schwarz dá
$\|f_0\|^2\ge1/L$ e $\|f_1\|^2\ge12/L^3$.
Todas as ordenadas até altura $T$ são anuladas nos dois sentidos.

### Produto no exterior

Para $x=|\Re z|>T$ e $|\Im z|\le1/2$, tome $\Re z=x$ por paridade.
Temos
$$
 \frac{|z^2-\nu_j^2|}{|z^2-\Omega_j^2|}
 \le\frac{(x-\gamma_j+1)(x+\gamma_j+1)}{x^2-\Omega_j^2}
 \le 1+\frac{3}{x-\Omega_j}.
$$
A soma dos recíprocos em $x=T$ é $O(L^2)$, por comparação com
a integral de $1/(T-t)$ na malha $2\pi/L$ até $\Omega_K<T-1$.
O fator extra no setor ímpar tem módulo $O(T^2)$ pela folga em
$\Omega_{K+1}$. A parcela decisiva é o produto constante. Por
Stirling e somação parcial,
$$
 \begin{aligned}
 \sum_{j=1}^K\log\frac{\Omega_j}{|\nu_j|}
 &\le K\log(\Omega_K/T)-K+\int_0^T N(t)\frac{dt}{t}
                              +O(\log(2+K))\\
 &\le -T/(2\pi)+O(L^2).
 \end{aligned}
$$
Na segunda linha usamos $\Omega_K<T$ e
$\int_0^T N(t)dt/t=N(T)-T/(2\pi)+O(\log^2 T)$,
integrando a contagem a partir de uma constante positiva abaixo
da primeira ordenada. No produto de $F_0$ essa soma entra duas vezes.
Assim $|F_p(z)|\le x^{-1}\exp(-2T/(2\pi)+O(L^2))$, pois o custo
da sinc e dos fatores polinomiais em $T$ cabe no erro logarítmico.
A mesma cota vale no ponto conjugado.
A contagem diádica dá $\sum_{|\Im\rho|>T}|\Im\rho|^{-2}
=O((\log T)/T)$. A série absoluta e os limites inferiores para
as normas provam (1), já que $4T/(2\pi)=4e\,e^L+O(L^2)$.

Em particular qualquer piso positivo $2^{-S_p(L)}$ teria de
satisfazer $S_p(L)\log2\ge4e\,e^L-O(L^2)$. Isto limita o que se
pode exigir numericamente em larguras grandes sem indicar o sinal
do mínimo real. Para tetos **finitos**, sem usar o termo $O(L^2)$,
veja os [testes harmônicos](HARMONIC.md).

## 2. Implicações para a estratégia de extensão

Ponha $D=L+1$, $h_0(L)=\exp(-48D^2)$ e
$P_t=\mathbf1_{(0,t]}(A_L)$. Em uma janela com piso estritamente
positivo vale, por Tonelli nas medidas espectrais de $Cg$,
$$
 C^*A_L^{-1}\mathbf1_{(0,1)}(A_L)C
 =C^*\mathbf1_{(0,1)}(A_L)C+\int_0^1 C^*P_t C\,\frac{dt}{t^2}.
$$
O átomo em 1 entra no complemento alto. Para $h\le h_0$ e
$L\ge3{,}30$ temos $\|C\|\le3D$ e
$A_h\succeq(\log(1/h)-7)I$, pelos argumentos de separação dos
contatos e energia de saltos da M195, §§1–2.
Uma lei $\|P_t C\|^2\le2D^2t^2$ para $0<t\le1$ daria no lado
esquerdo acima um custo $\le4D^2$, e nas energias $\ge1$ um custo
$\le9D^2$.

### Reconstrução da contradição anterior

Parta da M194 em $L_0=3{,}30$ com $\delta_0=2^{-484}$. Suponha a
lei forte no passo $h_0$. Para um piso declarado
$0<\delta\le1/2$, separe $u=P_{2\delta}f$ e $v=f-u$.
No cruzado de $v$ use metade de sua energia, ao custo de
$2(4+9)D^2\|g\|^2$ na faixa nova. Sobra $\delta\|v\|^2$. Há ainda
$21D^2\|g\|^2$ disponíveis para o cruzado de $u$ e uma reserva
$\|g\|^2$ na parte nova. Como
$\|P_{2\delta} C\|^2\le8D^2\delta^2$, o piso seguinte seria
pelo menos $\delta-8\delta^2/21\ge\delta/(1+\delta)$.
Por indução podemos tomar $\delta_n=(2^{484}+n)^{-1}$.
Até atingir qualquer largura $L$ há no máximo $1+L/h_0(L)$ passos,
pois todos os incrementos anteriores são pelo menos $h_0(L)$.
A inclusão por zero daria $\log(1/\lambda(L))=O(L^2)$, impossível
por (1). A contradição só requer a lei nos pontos de partida da
sequência, enquanto positivos.

### Constante crítica e localização

Uma versão mais localizada separa as duas hipóteses. Fixe
$\epsilon>0$. Suponha que em toda largura antiga positiva
$L\ge L_0$, para certo passo $h(L)>0$ e funções $B,H\ge0$,
$$
 \begin{aligned}
 \| A_L^{-1/2}\mathbf1_{(0,1)}(A_L) C_{L,h(L)}\|^2 &\le H(L),\\
 \|P_t C_{L,h(L)}\|^2 &\le B(L)t^{1+\epsilon},
                                  \quad 0<t\le t_0 ,
 \end{aligned}                                                \tag{2}
$$
com $t_0\in(0,1]$ fixo. Suponha $B,H$ polinomialmente limitadas e
$b(L)=\max(0,\log(1/h(L)))$ localmente limitada. Então é necessário
$$
 \limsup_{L\to\infty} e^{-L} b(L)\ \ge\ 4e\epsilon .            \tag{3}
$$
De fato as duas cotas persistem em passos menores por extensão
por zero no domínio de entrada. Escolha passo $e^{-F(L)}$, onde
$$
 F=b+48D^2+2H+2^{3+\epsilon}B+10 .
$$
Repetindo a absorção acima com $\delta_0$ reduzido se necessário
para que $2\delta_0\le t_0$, o bloco $v$ custa no máximo
$2(H+9D^2)$. Restam pelo menos $1+2^{3+\epsilon}B$ na faixa.
Obtemos o piso $\delta'=\delta-\delta^{1+\epsilon}/4$,
também quando $B=0$. Pelo teorema do valor médio,
$(\delta')^{-\epsilon}\le\delta^{-\epsilon}+c_\epsilon$
com $c_\epsilon$ fixo. Até $L$, o número de passos é no máximo
$1+L\exp(\sup_{[L_0,L]} F)$, que é finito por hipótese. Portanto
$$
 \log(1/\lambda(L))\le\epsilon^{-1}\sup_{[L_0,L]}F+O_\epsilon(\log L).
$$
Se a taxa superior de $b$ em (3) fosse menor que $4e\epsilon$,
o mesmo valeria para esse supremo de $F$ normalizado por $e^L$,
em contradição com (1).

Se a segunda lei em (2) vale até $t_0=1$, a primeira segue com
$H=B(1+1/\epsilon)$ pela identidade espectral. Em particular um passo
$\exp(-K e^L)$ com $K<4e\epsilon$ ainda é grande demais para essa
regra. A igualdade de constantes não é decidida. Para passos
$\min(h_0,\exp(-K e^{\alpha L}))$ com
$\alpha>1{,}19226430178502555$,
o [refinamento de amostragem da M195](../NUMERIA_V186_M195/SAMPLING_REFINEMENT.md)
dá, com $\epsilon=1$ e algum $K$ existencial, uma equivalência com RH.
Isso não fornece um passo global incondicional.

O expoente excessivo em (2) pertence ao **controle auxiliar**.
A condição física sobre o custo ponderado, tomada isoladamente,
não foi refutada. De fato o argumento pode ser aplicado se o ganho
$t^{1+\epsilon}$ for exigido só na escala $t=2\delta$ testada em
cada etapa. O ponto vulnerável é precisamente a atribuição de um
ganho supralinear ao pequeno grupo espectral junto ao piso.

## 3. Um traço logarítmico para as baixas energias

Podemos identificar o custo de uma faixa muito fina sem impor
uma potência fixa da energia. Nesta seção e na seguinte permitimos
também $\lambda(L)\le0$. Seja $E$ um subespaço espectral em energias
$\le r$ para $r$ fixo. Em cada compacto de larguras positivas,
$\|u\|_2\le1$, $u\in E$, implica
$$
 \|u\|_\infty+\|A_Lu\|_\infty\le c .
$$
Com efeito, os espectros têm limite inferior comum pela inclusão
na maior janela. O argumento por semigrupo em
[RESOLVENT da M195, §3](../NUMERIA_V186_M195/RESOLVENT.md) funciona
com a massa finita das translações e do polo da janela maior no lugar
da constante 45. Aplicar $e^{-tA_L}$ a $e^{tA_L}u$ e a
$A_Le^{tA_L}u$, $t>1/2$, dá as duas estimativas. A imersão compacta
mostra que o subespaço é de dimensão finita.

Fixe $0<b<1$ menor que metade da menor largura considerada.
Estenda $v(s)=u(L-s)$ por zero. Ponha
$$
 F_u(y)=\int_{be^{-y}}^b v(s)\,\frac{ds}{s}.
$$
Existe o funcional linear
$$
 \tau_L(u)=-\lim_{y\to\infty}\frac{F_u(y)}{2\sqrt y},
 \qquad F_u(y)=-2\tau_L(u)\sqrt y+O(1).                       \tag{4}
$$
Tanto o erro como a norma de $\tau_L$ na projeção são uniformes
nas condições acima. Uma mudança de $b$ altera o limite superior da
integral e desloca $y$ por constantes, portanto o limite é o mesmo.

**Prova.** No operador $A_L$ isolamos os saltos de tamanho $s<b$
com núcleo $1/(2s)$. O restante age de modo limitado em $L^\infty$,
pois $G(s)-1/(2s)$ é limitado junto a zero, $G$ é integrável na
parte distante e há somente as translações e o polo além do termo
diagonal. Portanto o operador dos saltos isolados aplicado a $v$ é
representado em $(0,L)$ por função uniformemente limitada.
Use como teste, em coordenada $z=L-x$, a função
$\phi_n(z)=\mathbf1_{(\rho_n/e,\rho_n)}(z)/z$ com
$\rho_n=be^{-n}$, $n\ge1$. Sua norma $L^1$ é 1 e sua variação total
na reta é $O(1/\rho_n)$. Para cada $n$ ela pertence ao domínio da
forma, pela estimativa de translações para funções limitadas de
variação finita. Teste com saltos truncados e depois remova o corte
por convergência das formas polarizadas.

Os saltos $0<s<\rho_n$ custam $O(1)$, pois
$$
 \left|\int\phi_n(z)(2v(z)-v(z+s)-v(z-s))\,dz\right|
 \le 2\|v\|_\infty s\,\operatorname{Var}(\phi_n).
$$
Para $\rho_n<s<b$ o termo $v(z-s)$ é nulo, e uniformemente em
$0<z<\rho_n$,
$$
 \int_{\rho_n}^b v(z+s)\,\frac{ds}{s}=F_u(n)+O(1).
$$
Basta deslocar o peso $\mathbf1_{(\rho_n,b)}(s)/s$, cujo erro
$L^1$ é $O(z/\rho_n)$ pela mesma desigualdade de variação.
Assim o teste completo dá
$$
 n(F_u(n+1)-F_u(n))-\tfrac12 F_u(n)=O(1).
$$
Ponha $p_1=1$, $p_{n+1}=p_n(1+1/(2n))$. Pela fórmula de Stirling,
$p_n=c_0\sqrt n(1+O(1/n))$ com $c_0>0$. A diferença entre termos
sucessivos de $F_u(n)/p_n$ é $O(n^{-3/2})$, logo essa sequência
converge com erro $O(n^{-1/2})$. O valor $F_u(1)$ é limitado e
a oscilação em cada intervalo $[n,n+1]$ também. Isto prova (4).

Na fórmula física para $C^*u(t)$, $0<t<h$, todas as parcelas são
uniformemente limitadas, exceto possivelmente
$-\frac12\int_0^b v(s)/(s+t)\,ds$.
O erro ao substituir o peso por $\mathbf1_{(t,b)}(s)/s$ tem norma
$L^1$ limitada por 2. Por (4),
$$
 C^*u(t)=\tau_L(u)\sqrt{\log(1/t)}+O(1)
 \quad\text{quase em toda parte}.
$$
Se $X=\log(1/h)$ e $e_h=\mathbf1_{(0,h)}/\sqrt h$, obtemos em
norma de operadores de $E$ para $L^2(0,h)$
$$
 C^*|_E=\sqrt{hX}\,e_h\tau_L|_E+O(\sqrt h).                   \tag{5}
$$
Com efeito $(\sqrt{X+y}-\sqrt X)^2\le y$ para $y\ge0$ e
$\int_0^h\log(h/t)\,dt=h$. A passagem não usa continuidade em
norma das translações no contato. Mesmo se $\log q=L$, o termo
traduzido na função $u$ é controlado pela norma $L^\infty$.

## 4. Derivadas à direita e autovalores múltiplos

Fixe uma largura $L$ e enumere os autovalores de $A_L$ em ordem
crescente, repetidos segundo a multiplicidade. Tome $N$ com
$\lambda_N(L)<\lambda_{N+1}(L)$ e $E$ o espaço dos primeiros $N$.
Use $A_E$ para a restrição. Para $1\le j\le N$,
$$
 \lambda_j(L+h)
  =\lambda_j\!\left(A_E-h\,(\tau_L|_E)^*\tau_L|_E\right)+o(h).
                                                               \tag{6}
$$
No segundo membro entende-se o operador
$A_E-h(\tau_L|_E)^*(\tau_L|_E)$ sobre $E$.

Para o limite superior use os testes
$u\oplus[-\sqrt{h/X}\,\tau_L(u)e_h]$.
A forma na faixa tem $A_h[e_h]=X+O(1)$. De fato os saltos de
tamanho $\ge h$ contribuem $2\int_h^\infty G(s)ds=X+O(1)$,
os menores contribuem $2\int_0^h sG(s)ds/h=O(1)$, e o restante
é limitado. Por (5) a energia total é
$A_E[u]-h|\tau_L(u)|^2+o(h)\|u\|^2$ e o quadrado da norma é
$(1+O(h/X))\|u\|^2$, entendendo as estimativas uniformemente na esfera.
O princípio de mínimo e máximo prova a desigualdade desejada.

Para o limite inferior escreva $f=u+v$, $u\in E$, $v\perp E$.
Subtraia a energia escalar $\mu$ em ambos os blocos, com
$\mu\in[\lambda_1(L)-1,(\lambda_N(L)+\lambda_{N+1}(L))/2]$.
A absorção do cruzado de $v$ custa na faixa no máximo
$2\|C\|^2/(\lambda_{N+1}-\lambda_N)$ por unidade de norma quadrada.
Como $\|C\|=O_L(1)$, a faixa ainda dispõe de $X-c_L>0$ para o
cruzado de $u$. A forma deslocada sobre $f\oplus g$ domina
$$
 (A_E-\mu I)[u]-\frac{\|C^*u\|^2}{X-c_L}
 =(A_E-\mu I)[u]-h|\tau_L(u)|^2+o(h)\|u\|^2 .
$$
Restrinja $u$ ao complemento dos primeiros $j-1$ autovetores
da matriz do segundo membro de (6), antes do erro.
Tome $\mu$ igual ao seu $j$-ésimo autovalor menos um majorante
$o(h)$ do erro em norma. O subespaço resultante tem codimensão
$j-1$ e a forma deslocada é não negativa nele. Isso prova (6).

Em um bloco de autovalor comum com autoespaço $E_\lambda$, as
derivadas à direita são os autovalores ordenados de
$-(\tau_L|_{E_\lambda})^*(\tau_L|_{E_\lambda})$. Para verificar
essa regra na matriz finita, conjugue $A_E+hB$ por $e^{hS}$
tomando $S$ anti-hermitiana com blocos
$S_{\lambda\mu}=-B_{\lambda\mu}/(\lambda-\mu)$ se
$\lambda\ne\mu$, zero nos blocos diagonais. Em
$e^{-hS}(A_E+hB)e^{hS}$ os blocos mistos são então $O(h^2)$.
Logo só a primeira derivada de cada grupo pode ser estritamente
negativa. Em particular, para $P_{\min}$ a projeção no fundo,
$$
 \boxed{
 -\partial_+\lambda(L)=\|\tau_L|_{\operatorname{ran}P_{\min}}\|^2
   =\lim_{h\downarrow0}\frac{\|P_{\min} C_{L,h}\|^2}{h\log(1/h)}.}
                                                               \tag{7}
$$
A identidade vale em todo $L>0$, mesmo sem inverter $A_L$.

Para integrar esses resultados, cada $\lambda_j$ é contínua.
O argumento de [M195, §6](../NUMERIA_V186_M195/UNIFORM_EXTENSION.md)
estende-se a $j$ vetores. Para o limite superior aproxime os
primeiros $j$ autovetores em norma de forma por funções suaves de
suporte estritamente interior, conservando os quocientes no espaço
finito por continuidade dos Grams. Para o inferior, ao longo de uma
subsequência minimizante estenda os $j$ vetores por zero a uma
janela maior comum. A compacidade em $L^2$ fornece limites
ortonormais suportados na janela limite. A semicontinuidade inferior
da energia em cada combinação linear e o princípio de mínimo e
máximo dão a desigualdade contrária.

Em qualquer compacto de larguras positivas os primeiros $j$ níveis
estão limitados pela inclusão de suportes. As derivadas à direita
ficam uniformemente limitadas por (4) e pela regra dos blocos.
O hiato usado para provar (6) é local e não aparece nessa cota.
Uma função contínua com derivada à direita entre $-M$ e $M$ é
$M$-Lipschitz. Para ver a desigualdade superior, subtraia uma
reta de inclinação $M+\epsilon$. A função resultante só pode
atingir o mínimo de um subintervalo fechado na ponta direita,
pois sua derivada à direita é estritamente negativa. Aplique
também à oposta e passe ao limite. Assim as derivadas podem
ser integradas na acepção de Lebesgue.

## 5. Custo ponderado da baixa energia

Agora suponha $A_L>0$ com piso positivo. Defina
$$
 \mathcal V(L)=\sum_{\lambda_j(L)<1}\log(1/\lambda_j(L)),
 \qquad P=\mathbf1_{(0,1]}(A_L).
$$
Em todo compacto que permanece positivo só há finitos índices
relevantes, pelo espectro discreto da maior janela e pela inclusão.
Escreva $u_j$ para uma base ortonormal de autovetores. Temos
$$
 \boxed{\partial_+\mathcal V(L)
 =\sum_{\lambda_j(L)\le1}\frac{|\tau_L(u_j)|^2}{\lambda_j(L)}
 =\lim_{h\downarrow0}
   \frac{\|C_{L,h}^*P A_L^{-1}P C_{L,h}\|}{h\log(1/h)}.}       \tag{8}
$$
A primeira igualdade decorre da regra de blocos e da soma dos traços
sobre cada multiplicidade. Os níveis só podem diminuir à direita por
inclusão, portanto os iguais a 1 entram na derivada. A segunda resulta
de (5) sobre $P$, pois no limite todas as componentes de saída
compartilham o mesmo vetor unitário $e_h$. O custo é uma soma com
pesos espectrais aplicados aos acoplamentos efetivos. Retirar o
átomo em 1 na projeção retiraria sua parcela no limite.

A fórmula é infinitesimal. Não substitui o teste de Schur em um
passo fixo sem controle do resto. Em particular, a projeção no
fundo sozinha fornece o seguinte critério localizado. Em todo
intervalo com início $L_0=3{,}30$ e fundo ainda positivo,
$$
 \int_{L_0}^B
  \frac{\|\tau_L|_{\operatorname{ran}P_{\min}}\|^2}{\lambda(L)}\,dL
  =\log\frac{\lambda(L_0)}{\lambda(B)}.                       \tag{9}
$$
Se o integrando fosse dominado, nas larguras antigas positivas,
por uma função integrável em todo compacto de $[L_0,\infty)$, não
poderia haver primeiro zero finito, por continuidade. O mesmo vale
se dominarmos a soma em (8). Reciprocamente, sob positividade em
todas as larguras essas quantidades são localmente limitadas pela
compacidade, (4) e monotonicidade do fundo. Logo a mera existência
dessa dominação é equivalente à positividade global e portanto
a RH pela M194. Ela não é assumida.

Por (1) e (9), se todas as janelas forem positivas a integral em
(9) terá de ser pelo menos $4e\,e^B-O(B^2)$, mesmo mantendo só a
contribuição do fundo. De fato, usando ambos os setores em (1),
a segunda energia ordenada também é no máximo
$\exp(-4e\,e^B+O(B^2))$, pois os testes de paridade oposta são
ortogonais para a norma e para a forma. Assim a integral de (8)
terá de ser pelo menos $8e\,e^B-O(B^2)$. A necessidade de crescimento
é compatível com reservas positivas em todo compacto. Obter um
controle superior independente de RH continua em aberto.

## 6. Quantos níveis pequenos são inevitáveis

A exigência sobre (8) é mais forte quando se testa um subespaço
inteiro. Para $0<r\le1$ fixo ponha
$$
 \beta(r)=\frac{8r^2 e^{1-r}}{\pi^2},
 \qquad j_r(L)=\lfloor\beta(r)e^L\rfloor .
$$
Para todo $L$ suficientemente grande, **incondicionalmente**,
$$
 \boxed{\lambda_{j_r(L)}(L)
 \le\exp\big(-4(1-r+16r^2/\pi^4)e^{1-r} e^L+O_r(L^2)\big).}               \tag{10}
$$
O teste abaixo tem ao menos $\lceil j_r(L)/2\rceil$ dimensões em
cada paridade e controla o módulo do quociente em todo o subespaço.
Se houver espectro negativo, o princípio de mínimo e máximo só
fornece o limite superior em (10).

### Controle da norma antes das translações

Construa $F_0$ do §1 na largura $M=L-r$ e ponha agora
$T=2\pi e^{M+1}-M^2$, $\Omega_j=2\pi j/M$, $K=N(T)$.
Para $|x|\le T/2$ real, exceto em um conjunto de medida $o(1)$,
$$
 \log |F_0(x)|\ \ge\ -\frac{\pi}{4}|x|+\frac{x^2}{\pi T}-O(M^2).               \tag{11}
$$
Para provar isto basta tratar $x>0$. Exclua vizinhanças fechadas
de raio $q=e^{-4M}$ de zero, dos $\gamma_j$ até $T$ e dos pontos
de malha $\Omega_j$ até $T$. A medida excluída, mesmo contando as
reflexões, é $O(qMT)$. A sinc na região restante tem logaritmo de
módulo pelo menos $-O(M)$, pela distância aos zeros da senoide.

Para $f_x(t)=\log|1-x^2/t^2|$ cada numerador do produto satisfaz
$$
 \log|1-x^2/\nu_j^2|
 \ge f_x(\gamma_j)-\log(1+\eta_j^2/\gamma_j^2).
$$
O erro somado é $O(1)$, pela contagem de zeros. Substituir a soma
dos denominadores até $K$ pela soma até $\lfloor MT/(2\pi)\rfloor$
custa $O(M^2)$, pois a diferença das contagens é $O(M^2)$ e os
pontos adicionais estão em $[3T/4,T]$. Por somação parcial,
$$
 \sum_{j\le K} f_x(\gamma_j)-\sum_{\Omega_j\le T}f_x(\Omega_j)
 =
 \frac{1}{2\pi}\int_0^T f_x(t)
           \big(\log(t/(2\pi))-M\big)\,dt+O(M^2).
$$
Com efeito, as contagens diferem das primitivas de
$\log(t/(2\pi))/(2\pi)$ e $M/(2\pi)$, iniciadas em zero, por
$O(M)$ uniformemente até $T$. Fora de $(0,q)$ e de $|t-x|<q$,
a função $f_x$ tem módulo e variação total $O(M)$, por monotonia
em cada lado de $x$ e pela fatoração
$\log|t-x|+\log(t+x)-2\log t$. As regiões omitidas não contêm
massas discretas e custam $O(qM^2)$ nas integrais. Para este último
limite basta Cauchy–Schwarz, pois em cada intervalo de comprimento
$\le2q$ a integral do quadrado de cada logaritmo é $O(qM^2)$,
integrando primeiro a distância até $q$ da singularidade.

Ponha $y=x/T$. Como $\log(T/(2\pi))-M=1+O(M^2/T)$, a integral
com seu coeficiente é
$$
 \frac{T}{2\pi}\int_0^1 \log|1-y^2/u^2|(1+\log u)\,du+O(M^2).
$$
Aqui $\int_0^\infty \big|\log|1-y^2/u^2|\big|\,du=O(y)$ por escala.
Estender o limite superior de 1 a infinito só diminui a integral
principal, pois a parcela acrescentada é negativa. A substituição
$u=yv$ e as identidades
$$
 \int_0^\infty\log|1-v^{-2}|\,dv=0,\qquad
 \int_0^\infty \log v\,\log|1-v^{-2}|\,dv=-\pi^2/2
$$
dão o valor $-\pi x/4$ após a extensão. Antes da extensão há um ganho
de pelo menos $x^2/(\pi T)$. Com efeito,
$$
 \int_1^\infty\log(1-y^2/u^2)(1+\log u)\,du
 \le -y^2\int_1^\infty(1+\log u)u^{-2}\,du=-2y^2 .
$$
Para verificar as identidades, integre por partes com primitivas
$v$ e $v\log v-v$, retirando $(1-\epsilon,1+\epsilon)$.
Os termos de borda em 1 se cancelam no limite. A derivada do
logaritmo é $2/(v(v^2-1))$, e a primitiva
$\frac12\log|(v-1)/(v+1)|$ mostra que o valor principal de
$\int_0^\infty dv/(v^2-1)$ é zero. Finalmente,
$$
 \int_0^\infty\frac{\log v}{v^2-1}\,dv
 =2\int_0^1\frac{-\log v}{1-v^2}\,dv
 =2\sum_{k\ge0}(2k+1)^{-2}=\pi^2/4 .
$$
Isto conclui a prova de (11). Nenhuma hipótese de separação entre
zeros ou de localização na reta foi usada.

### Um subespaço de translações

Tome $n=\lceil\beta(r)e^L/2\rceil$, $d=r/(2n)$ e $B=\pi/d$.
Assim $B=(4r/\pi^2)T+O_r(M^2)<T/2$. Use as transformadas
$$
 F(z)=F_0(z)P(z),\qquad
 P(z)=\sum_{k=-n}^n c_k e^{ikdz},\qquad \sum_k |c_k|^2=1 .
$$
As funções físicas são combinações de translações de amplitude
$\le r/2$, logo ainda cabem na largura $L$. A ortogonalidade das
exponenciais em $[-B,B]$ e $F_0(0)=1$ garantem a independência
linear da família de translações.
As escolhas $c_{-k}=c_k$ e $c_{-k}=-c_k$ dão respectivamente
$n+1$ e $n$ dimensões. A integral de $|P|^2$ em $[-B,B]$ é $2B$
por ortogonalidade. O minorante
$-\pi |x|/4+x^2/(\pi T)$ decresce em $|x|$ até $T/2$.
A região excluída em (11) perde $o(B)$, pois
$|P|^2\le2n+1$ na reta. Plancherel dá
$$
 \|f\|^2\ \ge\ \frac{B}{2\pi}
                  \exp(-\pi B/2+2B^2/(\pi T)-O(M^2)).
$$
Na faixa $|\Im z|\le1/2$ temos $|P(z)|^2\le(2n+1)e^{r/2}$.
A soma absoluta do §1 continua limitada por
$\exp(-2T/\pi+O_r(M^2))$, incluindo esse fator. Logo
$$
 \frac{|A_L[f]|}{\|f\|^2}
 \le\exp\big(-2T/\pi+\pi B/2-2B^2/(\pi T)+O_r(M^2)\big)
 =\exp\big(-4(1-r+16r^2/\pi^4)e^{1-r}e^L+O_r(L^2)\big).
$$
Isso demonstra (10) e sua versão por paridade.

### Consequência para o custo de borda

Se houver positividade em todas as larguras, então
$$
 \boxed{\liminf_{L\to\infty}e^{-2L}\mathcal V(L)
       \ \ge\ \frac{4(e^2-1)}{\pi^2}+\frac{256}{\pi^6}.}                       \tag{12}
$$
De fato, para uma partição fixa de $[0,1]$ em cada faixa de
índices $j_{r_{i-1}}(L)<j\le j_{r_i}(L)$ use (10) na ponta direita,
com $j_0=0$. Inclua a última faixa até $r=1$. Tome o limite inferior antes de refinar a
partição, sem exigir uniformidade do erro em $r$. A função
$\beta$ é crescente e a soma limite é
$$
 \int_0^1 4(1-r+16r^2/\pi^4)e^{1-r}\,d\beta(r)
 =\frac{4(e^2-1)}{\pi^2}+\frac{256}{\pi^6}.
$$
O primeiro termo vem da integral de $(1-r)r(2-r)e^{-2r}$,
igual a $(1-e^{-2})/8$, multiplicada por $32e^2/\pi^2$.
Para a correção use a primitiva $r^4 e^{-2r}/2$ de
$r^3(2-r)e^{-2r}$.
Por (8) o mesmo limite inferior vale para a integral da resposta
ponderada de borda desde $L_0$ até $L$, normalizada por $e^{2L}$.
Por exemplo, um majorante dessa resposta da ordem de
$e^{(2-\epsilon)L}$ com $\epsilon>0$ seria insuficiente para
descrever janelas positivas arbitrariamente grandes. Este resultado
também não controla o resto de (5) em uma largura variável. Não se
pode transpor (12) para o custo de um passo fixo sem essa análise.
