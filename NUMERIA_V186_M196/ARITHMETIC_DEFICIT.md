# M196 · Déficits unilaterais e custo de Schur

Os resultados sobre somas assinadas nesta nota são independentes da
montagem nas novas larguras de 1,71 e 1,72. O enunciado da seção 6
utiliza somente o piso já provado em 1,69. As referências a RH em
implicações condicionais são explícitas.

## 1. Enunciados e normalização

Fixe $\ell=161/100$ e escreva $q=p^k$ com $p$ primo e $k\ge1$,
$u_q=\log q$, $c_q=(\log p)/\sqrt q$. Com $v_+=\max(v,0)$, ponha
$$
\begin{aligned}
 w(v)&=(1-|v|/\ell)_+,& K(z)&=\int_{-\ell}^{\ell}w(v)e^{zv}dv
                 =4\sinh^2(\ell z/2)/(\ell z^2),\\
 H&=K(1/2),& B_0(R)&=H e^{R/2}-\sum_q c_q w(R-u_q).
\end{aligned}
$$
O valor removível é $K(0)=\ell$. Seja $r_0=\ell$, e sejam $r_j$,
$j\ge1$, os valores distintos $u_q\pm\ell>\ell$ em ordem crescente.
A soma da M195 é
$$
 A(T)=\sum_{j\ge1,\ r_j\le T} a_j B_0(r_j)_+,
 \qquad a_j=\frac{r_{j+1}-r_{j-1}}2.
$$
Seja $\Delta=\sup_\rho|\Re\rho-1/2|$ nos zeros não triviais de
$\zeta$. Aqui provamos a existência do **limite ordinário**
$$
 \boxed{\lim_{T\to\infty}\frac{\log(1+A(T))}{T}=\Delta},
 \qquad \liminf_{T\to\infty} A(T)/T>0{,}00002976 .             \tag{1}
$$
A estimativa linear é reforçada para $0{,}00534988$ em (7).
A taxa continua válida restringindo a soma a $T-\log T\le r_j\le T$.
Em particular, se RH for falsa, $A(T)/T\to\infty$. A
[M195](../NUMERIA_V186_M195/ARITHMETIC_DEFICIT.md) obteve o limite
superior e, sob RH, a existência de um limite linear positivo.

Para dois suportes $[0,\ell],[R,R+\ell]$, $R\ge\ell$, denotemos por
$A_\ell$ o operador físico S37 no primeiro, $C_R$ o cruzado do segundo
para o primeiro e $e=\ell^{-1/2}\mathbf1_{[0,\ell]}$, identificando a
segunda cópia por translação. Chamaremos $D(R)=\langle e,C_R e\rangle$
e $S=\langle e,A_\ell e\rangle$. Vale $S>0$ e $A_\ell$ tem piso positivo
por restrição da [M195](../NUMERIA_V186_M195/PROOF.md). Os retângulos
estão no domínio de operador, pois suas transformadas decaem como
$O(1/(1+|t|))$ e o multiplicador cresce logaritmicamente. O cruzado
é limitado mesmo no contato pela estimativa de Carleman de
[RESOLVENT, §1](../NUMERIA_V186_M195/RESOLVENT.md).

Por integração ou pela [fórmula explícita da M194](../NUMERIA_V186_M194/EXTENSION.md),
com as justificativas de [M195, §3](../NUMERIA_V186_M195/ARITHMETIC_DEFICIT.md),
$$
 \begin{aligned}
 D(R)&=\sum_\rho K(z_\rho)e^{z_\rho R}=B_0(R)-J_*(R),
 & z_\rho&=\rho-\tfrac12,\\
 J_*(R)&=\ell^{-1}\sum_{j\ge1}e^{-s_j(R-\ell)}
                 (1-e^{-s_j\ell})^2/s_j^2,
 &s_j&=2j+\tfrac12 .
 \end{aligned}                                                \tag{2}
$$
As duas translações estão no operador físico, mas entre esses
suportes só um sentido entra em $C_R$. O outro está no adjunto.
O termo $j=0$ do núcleo arquimediano cancela $He^{-R/2}$ do polo.
A série nos zeros conta multiplicidades, é real e par por simetria
funcional e conjugação, e define $D$ em toda a reta. Converge
absolutamente em cada compacto, pois os coeficientes são
$O_\ell((1+|\Im\rho|)^{-2})$ e há $O(\log(2+|t|))$ zeros por
intervalo unitário. Assim $|D(R)|\le C_\ell e^{\Delta |R|}$.

As massas $\sum a_j(\pm D(r_j))_+$ têm a mesma taxa de (1). Para os
dois sinais, as somas dos **custos de Schur**
$$
 \mathcal C_\pm(T)=\sum_{j\ge1,\ r_j\le T}
           a_j\,\frac{(\pm D(r_j))_+^2}{S}
$$
têm taxa $2\Delta$. As duas conclusões também valem na janela
terminal de comprimento $\log T$. A seção 4 identifica o problema
variacional exato e estende a taxa a um custo de operadores.

## 2. Separação por um núcleo positivo de $\xi$

Escreva $\xi(s)=\frac12s(s-1)\pi^{-s/2}\Gamma(s/2)\zeta(s)$ e
$F(z)=\xi(1/2+z)$. Defina
$$
 \Phi(t)=e^{t/2}\sum_{n\ge1}(4u_n^2-6u_n)e^{-u_n},
 \qquad u_n=\pi n^2 e^{2t}.
$$
Então $\Phi$ é par, estritamente positiva e
$$
 F(z)=\int_{\mathbb R} e^{zt}\Phi(t)\,dt .
$$
De fato, $g(t)=\sum_{n\ge1}e^{-u_n}$ satisfaz
$g(t)=e^{-t}g(-t)+(e^{-t}-1)/2$ pela fórmula de Poisson para a
gaussiana. Aplicando $e^{t/2}(\partial_t^2+\partial_t)$ obtemos
a paridade. A positividade para $t\ge0$ segue de $u_n\ge\pi$.
Para $\Re s>1$, o integral de $e^{st}g(t)$ vale
$\pi^{-s/2}\Gamma(s/2)\zeta(s)/2$. Duas integrações por partes,
com termos de fronteira nulos pela identidade de $g$ e o decaimento
à direita, dão a fórmula. A continuação é inteira pois
$\Phi(t)\ll\exp(9|t|/2-\pi e^{2|t|})$, diretamente da série em
$t\ge0$ e da paridade.

**Lema de separação.** Fixe um zero $z_0=\rho_0-1/2$ de $F$ de
multiplicidade $m$, com $\sigma=\Re z_0\ge0$. Defina $\phi_0=\Phi$ e
$$
 \phi_{j+1}(t)=\int_t^\infty e^{z_0(s-t)}\phi_j(s)\,ds,\qquad 0\le j<m .
$$
Então
$$
 |\phi_j(t)|\le2^{-j}\Phi(t),\qquad
 \int_{\mathbb R}e^{zt}\phi_j(t)\,dt=\frac{F(z)}{(z-z_0)^j}
 \quad(0\le j\le m),                                          \tag{3}
$$
incluindo o valor removível. Para provar a indução, a transformada
anterior é nula em $z_0$ para $j<m$. Podemos usar o negativo da
integral de $-\infty$ a $t$ quando $t<0$. Para $v,r\ge0$ obtemos
termo a termo
$$
 \Phi(v+r)\le\frac{\Phi(v)}{1-3/(2\pi)}
      \exp(9r/2-\pi(e^{2r}-1)).
$$
Multiplique por $e^{r/2}$ e integre. A mudança $y=e^{2r}-1$ e
$(1+y)^{3/2}\le(1+y)(1+y/2)$ limitam o fator por
$$
 \frac{1/\pi+3/(2\pi^2)+1/\pi^3}{2(1-3/(2\pi))}<\tfrac12.
$$
Vale a mesma cota à esquerda por paridade e $|\Re z_0|\le1/2$.
Isso prova o controle pontual. A relação
$\phi_{j+1}'=-\phi_j-z_0\phi_{j+1}$ integrada por partes dá o
passo na transformada. A construção trata ordenadas coincidentes
e zeros múltiplos sem supor separação entre eles.

A convergência absoluta em (2) e a majorante
$C_\ell e^{\Delta |X|+|t|/2}\Phi(t)$ permitem integrar termo a termo.
A convolução com $\Phi$ anula todas as frequências em $D$ e a de
$\phi_m$ retém apenas a escolhida. Explicitamente,
$$
 \int\Phi(t)D(X+t)\,dt=0,\qquad
 \int\phi_m(t)D(X+t)\,dt=
    m K(z_0)e^{z_0 X}\frac{F^{(m)}(z_0)}{m!}.
$$
As duas partes de sinal têm o mesmo integral com peso $\Phi$.
Assim, para cada sinal,
$$
 \boxed{\int\Phi(t)(\pm D(X+t))_+\,dt
      \ \ge\ b_{\rho_0} e^{\sigma X}},\qquad
 b_{\rho_0}=2^{m-1}\left|m K(z_0)\frac{F^{(m)}(z_0)}{m!}\right| . \tag{4}
$$
Se $\sigma>0$, então $K(z_0)\ne0$, já que seus zeros são imaginários
puros. Para a cota linear basta **um** zero na reta com $K(z_0)>0$,
independentemente dos outros zeros. O cálculo da seção 7 certifica
tal zero simples e $b_{\rho_0}/F(0)>0{,}00002976$.

## 3. Uma taxa em toda janela terminal

Fixe $X=T-\frac12\log T$ e $d=\frac12\log(T/2)$.
A parte de $|t|>d$ na esquerda de (4) custa no máximo
$$
 C_\ell e^{T/2}\int_d^\infty\exp(5r-\pi e^{2r})\,dr
   \ll_\ell \exp((1-\pi)T/2+O(\log T)).
$$
Usamos apenas $0\le\Delta\le1/2$ e a mudança $y=e^{2r}$.
Como $\Phi$ é limitada, para qualquer zero alvo com $b_{\rho_0}>0$
obtemos, para todo $T$ suficientemente grande e em cada sinal,
$$
 \int_{X-d}^{X+d}(\pm D(R))_+\,dR
   \gg_{\ell,\rho_0} e^{\sigma T}T^{-\sigma/2}.                 \tag{5}
$$
O intervalo de integração tem distância $(\log2)/2$ das duas
pontas de $[T-\log T,T]$. Assim também evitamos dificuldades ao
cortar células de integração na soma discreta.

Para detalhar a passagem aos nós, ponha
$m(t)=(r_{N(t)}+r_{N(t)+1})/2$ para $N(t)=\max\{j:r_j\le t\}$.
Em [M195, §5](../NUMERIA_V186_M195/ARITHMETIC_DEFICIT.md) o erro
do trapézio foi tratado com o teorema incondicional de Baker, Harman
e Pintz sobre lacunas de primos. Em particular
$r_{j+1}-r_j\ll_\ell e^{-19r_j/40}$ e $m(t)=t+o(1)$. Para cada
$g=B_{0,+},D_+,(-D)_+$ vale
$$
 \sum_{j\ge1,\ r_j\le t}a_j g(r_j)=\int_\ell^{m(t)} g(R)\,dR
                  +C_g+O_\ell(e^{-9t/20}).                    \tag{6}
$$
Com efeito, além do caso de $B_{0,+}$, a mesma estimativa se
aplica a $B_0$ sem tomar parte positiva. Dentro da célula a segunda
derivada é positiva como medida, pois as únicas quebras internas
são centros de triângulos. A soma das variações de inclinação nas
células em $[n,n+1]$ é $O_\ell(e^{n/2})$ pela cota de Chebyshev
para as potências desses centros e pelo termo exponencial. O erro
absoluto integrado é limitado pela variação vezes o quadrado do maior
vão dividido por 8. Na meia célula final basta a cota de primeira
derivada $O_\ell(e^{n/2})$ e o quadrado do vão. Para $(-B_0)_+$
subtraia o caso de $B_0$ ao de $B_{0,+}$. Finalmente em cada sinal
o custo de trocar $B_0$ por $D$ na integral e na soma tem cauda
$O_\ell(e^{-5t/2})$ por (2) e pela limitação da massa dos pesos
em intervalos unitários. Isso apenas modifica a constante.

Subtraia (6) em $T-\log T$ de (6) em $T$. A diferença de integrais
contém o intervalo de (5). Os erros são $o(1)$, e a inclusão do
possível nó na ponta esquerda só aumenta a soma positiva. Para $A$
use também $B_{0,+}\ge D_+$. Isto dá a cota inferior em (1) para todo
$\sigma>0$ assim realizado, e para $\sigma=0$ com o zero certificado.
Para os custos quadráticos aplique Cauchy–Schwarz com pesos $a_j$,
cuja soma na janela é $O(\log T)$. Assim a taxa inferior dos custos
é pelo menos $2\sigma$. Tomando o supremo, usando a simetria funcional
e as cotas superiores que decorrem de (2), provam-se os limites.
Nenhuma destas passagens exige que o supremo seja atingido.

Para o limite inferior **linear**, integre (4) no zero certificado
com $\sigma=0$, agora em $\log T\le X\le T-\log T$. Restrinja
$|t|\le\frac12\log T$ com perda total $o(1)$ pela mesma estimativa
de cauda. Todo $X+t$ está em $[\ell,m(T)]$ para $T$ grande.
Tonelli e $\int\Phi=F(0)$ dão
$$
 b_{\rho_0}(T-2\log T)-o(1)
 \le F(0)\int_\ell^{m(T)}(\pm D(R))_+\,dR .
$$
Por (6) e pela auditoria do zero isto encerra a prova de (1).


### Uma estimativa linear mais forte por médias moduladas

O argumento anterior dá a constante intermediária registrada em
`xi.linear_lower`. Podemos conservar toda a amplitude do coeficiente
certificado em `xi.K` antes de separar os sinais. Seja $i\gamma$ o
zero simples da seção 7. Provaremos
$$
 \liminf_{T\to\infty}\frac{A(T)}T\ge\frac{K(i\gamma)}2
           >0{,}00534988 .                                     \tag{7}
$$
Se o limite inferior é infinito, a cota já vale. Caso contrário
escolha uma sequência $T\to\infty$ na qual o quociente converge a
esse limite finito. Ponha $s=m(T)$ e $q=\log T$ nesta demonstração.
Por (6), $\int_\ell^s D_+\ll T$. Integre
$\int\Phi(t)D(X+t)_+dt=\int\Phi(t)(-D(X+t))_+dt$
em $X\in[\ell+q,s-q]$. As contribuições de $|t|>q$ são $o(1)$
pela cauda duplamente exponencial. O primeiro lado é $O(T)$ por
Tonelli. O segundo domina
$(\int_{-1}^1\Phi)\int_{\ell+q+1}^{s-q-1}(-D)_+$.
Assim a integral de $|D|$ nesse último intervalo também é $O(T)$.

Escolha $a\in[3q,\sqrt T]$ e $b\in[s-\sqrt T,s-3q]$ de modo que a
integral de $|D|$ à distância $\le q$ dessas pontas seja
$O(\sqrt T\log T)$. Há tais pontos pela média sobre cada intervalo
de escolha e pelo limite integral acima. Temos $b-a\sim T$.
Para $(\phi,\omega)=(\Phi,0)$ ou $(\phi_1,\gamma)$ com $z_0=i\gamma$,
a mudança $R=X+t$ dá
$$
 \int_a^b e^{-i\omega X}\int\phi(t) D(X+t)\,dt\,dX
 =\left(\int\phi(t)e^{i\omega t}dt\right)
       \int_a^b e^{-i\omega R}D(R)dR+o(T).
$$
De fato, para $|t|\le q$ a diferença entre os intervalos de
integração está nas faixas de pontas escolhidas. No restante vale a
mesma estimativa de cauda, usando (3). Para $\Phi$ o lado esquerdo
é zero e o fator à direita é $F(0)>0$. Para $\phi_1$ o lado
esquerdo é $(b-a)K(i\gamma)F'(i\gamma)$ e o fator à direita é
$F'(i\gamma)\ne0$. Portanto $\int_a^b D=o(T)$ enquanto
$\int_a^b|D|\ge(b-a)K(i\gamma)-o(T)$. A igualdade
$2D_+=|D|+D$ e (6) provam (7) nessa sequência, sem supor alinhamento
dos demais zeros.

## 4. Ligação direta com o resolvente

Adote o produto interno antilinear à esquerda. Com os blocos da
[M195, §2](../NUMERIA_V186_M195/RESOLVENT.md), tome no intervalo antigo
um retângulo unitário $e$ de comprimento $\ell$ e $A$ seu operador
físico na janela antiga inteira. Para a representação do custo
completo supomos um piso positivo nessa janela antiga, como o que
foi certificado quando seu comprimento é $\ell$. Ponha
$$
 U=Ae/\|Ae\|,\qquad Q=I-UU^*,\qquad F_e=e/\langle U,e\rangle.
$$
Então $U^*F_e=1$ e $QAF_e=0$. É suficiente ter $F_e$ no domínio
do operador e $U$ em $L^2$. Com efeito $f=F_e x+z$, $x=U^*f$,
$z\in QL^2$ no domínio de forma se $f$ está nele. A parcela
mista antiga é nula, de modo que a separação é exata. O teste
variacional sobre $x$ dá
$$
 M=\|Ae\|^2/S,\quad J_0=F_e^* C,\quad
 J_0^* M^{-1}J_0=\frac{(C^*e)(C^*e)^*}{S}
            \preceq C^* A^{-1} C .                           \tag{8}
$$
A igualdade no bloco escalar usa apenas $S>0$. Para a desigualdade
é preciso que a inversa positiva completa exista. A estimativa não
divide pela menor energia da janela grande. Tomando $C=C_R$ entre
as duas janelas de comprimento $\ell$ e testando na entrada $e$,
obtemos precisamente $D(R)^2/S$. As somas $\mathcal C_+$ e
$\mathcal C_-$ atribuem cada custo ao sinal do cruzado no respectivo
nó, sem sobreposição.

**Custo completo normalizado.** Há uma versão que usa todos os modos
de ambas as janelas fixas. Para $R\ge\ell$ ponha
$$
 \mathcal N(R)=\|A_\ell^{-1/2} C_R A_\ell^{-1/2}\|^2 .
$$
É o supremo de $|\langle f,C_R g\rangle|^2/(A_\ell[f]A_\ell[g])$
sobre vetores não nulos do domínio de forma. Então
$$
 \frac{|D(R)|^2}{S^2}\le\mathcal N(R)\le C_\ell' e^{2\Delta R},
 \qquad
 \lim_{T\to\infty}
 \frac{\log(1+\sup_{T-\log T\le R\le T}\mathcal N(R))}{T}=2\Delta .
 \tag{9}
$$
A cota inferior é (8) na mesma entrada, normalizada pela energia
nova. Para a cota superior, faça a transformada
$F_f(z)=\int_0^\ell f(x)e^{izx}dx$ e ponha $v_\rho=z_\rho/i$.
A fórmula explícita polarizada para $f$ e uma cópia de $g$ deslocada
por $R$ dá
$$
 \langle f,C_Rg\rangle
       =\sum_\rho\overline{F_f(\bar v_\rho)}F_g(v_\rho)e^{z_\rho R}.
$$
Essa identidade não transforma multiplicidades em frequências
independentes. Para estendê-la de funções suaves ao domínio basta
verificar
$$
 \sum_\rho |F_f(v_\rho)|^2\ll_\ell A_\ell[f].
$$
A submédia de $|F_f|^2$ em discos de raio 1, com sobreposição
$O(\log(2+|t|))$ pela contagem de zeros, dá o majorante
$$
 C\int_{-3/2}^{3/2}\int_{\mathbb R}
       \log(2+|t|)|F_f(t+iu)|^2dt\,du.
$$
Para $|u|\le3/2$ a multiplicação por $e^{-ux}$ no suporte pode
ser substituída por um multiplicador suave de suporte compacto com
todas as derivadas uniformemente limitadas. Pela desigualdade
$2+|t|\le(2+|t-s|)(2+|s|)$ e Young em Fourier, o integral interno
é limitado por constante vezes o mesmo integral em $u=0$. Este se
controla pela forma positiva, pois o símbolo arquimediano difere
de $\log(2+|t|)$ por uma função limitada, o resto do operador é
limitado e o piso antigo absorve a norma quadrada. A densidade de
suaves no domínio é a de [M194](../NUMERIA_V186_M194/EXTENSION.md).
Conjugação permuta os pontos $v_\rho$ pela simetria funcional.
Cauchy–Schwarz prova a cota superior, e (5) implica a taxa de (9)
pela passagem da média ao supremo.

Sob RH a própria soma polarizada é um produto em $\ell^2$ com fases
unitárias e normas quadradas $A_\ell[f],A_\ell[g]$. Logo
$\mathcal N(R)\le1$. Além disso $\limsup_{R\to\infty}\mathcal N(R)=1$.
De fato, a série de $D$ tem então coeficientes não negativos de
soma $S$. Para cada conjunto finito de ordenadas, aproximação
simultânea de Dirichlet dá tempos arbitrariamente grandes em que as
fases ficam tão próximas de 1 quanto se queira. Se os denominadores
permanecem limitados, há um período comum e usam-se seus múltiplos.
A cauda da série é absolutamente somável, logo existe uma sequência
com $D(R)\to S$. A conclusão segue de (9).
Se RH falha, (9) implica $\limsup\mathcal N(R)=\infty$.

**Alcance lógico.** O majorante subexponencial de $A(T)$ e o de
$\mathcal N(R)$ para todos os $R$ grandes equivalem individualmente
a RH. A limitação uniforme de $\mathcal N(R)$ também equivale a RH.
Continua disponível incondicionalmente a cota da
[M195, §4](../NUMERIA_V186_M195/ARITHMETIC_DEFICIT.md)
$A(T)\ll\exp(T/2-cT^{3/5}(\log T)^{-1/5})$ para algum $c>0$.
Aqui não se demonstrou a taxa zero nem o sinal eventual nos centros
primos. Sob RH, (6) e o argumento de média quase periódica de M195
dão $A(T)/T\to\mu>0$.

## 5. Um bloco antigo contra a faixa nova completa

Use $e$ em $[0,\ell]$ e toda a faixa $[L,L+h]$, $L>\ell$,
$0<h<\log2$. Para $u=L+v$, $0<v<h$, defina
$$
 b(u)=2(1-e^{-\ell/2})e^{u/2}
 -\sum_{j\ge1}\frac{1-e^{-s_j\ell}}{s_j}e^{-s_j(u-\ell)}
 -\sum_{q:\ u_q<u<u_q+\ell}c_q.
$$
A integração no retângulo antigo dá $C^*e(v)=b(L+v)/\sqrt\ell$.
O termo $e^{-(u-x)/2}$ do polo foi cancelado pelo primeiro termo
da série de $G(u-x)=e^{-(u-x)/2}/(1-e^{-2(u-x)})$.
Os sinais de entrada e saída dos átomos são opostos. Na igualdade
a escolha de extremo não altera a integral. Por (8), o custo em norma
na redução antiga ao retângulo é exatamente
$$
 \|\mathcal R_e\|=\frac{1}{\ell S}\int_0^h b(L+v)^2dv,
 \qquad \mathcal R_e=\frac{(C^*e)(C^*e)^*}{S}.               \tag{10}
$$
Se também restringirmos a entrada à constante unitária, o custo
será $(\int_0^h b(L+v)dv)^2/(h\ell S)$. Substituir a integral do
quadrado pelo quadrado da média pode subestimar muito a resposta,
sobretudo através do contato de 31.

Na faixa, a energia de saltos acima de $h$ contribui
$2\int_h^\infty G(r)dr$ vezes a norma quadrada. Não há translação
aritmética interna e a parte negativa do polo tem módulo em norma
$2\sinh(h/2)-h$ pela decomposição par e ímpar em torno do centro.
Com $\alpha_0=\psi(1/4)-\log\pi$ e $z=e^{-h/2}$, temos portanto
$$
 A_h\succeq d_h I,\quad
 d_h=\alpha_0+\log\!\frac{1+z}{1-z}+2\arctan z+h-2\sinh(h/2).
$$
Reservando $S/2$ na direção antiga e usando Young uma vez, a perda
na faixa é $2\|\mathcal R_e\|$. A tabela dá aproximações, com
$h_0(L)=e^{-48(L+1)^2}$. A última coluna arredonda para baixo.

| $L$ | $h$ | Custo na constante dividido por $h$ | $\|\mathcal R_e\|/h$ | $d_h-2\|\mathcal R_e\|$ maior que |
|---:|---:|---:|---:|---:|
| 3,38 | 0,04 | 0,048650 | 0,057842 | 0,7791 |
| 3,38 | 0,06 | 0,093582 | 0,294279 | 0,3330 |
| 3,42 | 0,02 | 0,227148 | 0,767152 | 1,4562 |
| 3,38 | $h_0(L)$ | 0,149068 | 0,149068 | 918 |
| 3,42 | $h_0(L)$ | 0,002912 | 0,002912 | 935 |
| 3,44 | $h_0(L)$ | 2,468223 | 2,468223 | 943 |

Em todos os casos há piso $S/2>1/32$ no espaço formado pela
constante antiga e **todos** os modos da nova faixa. Os intervalos
na terceira e na quarta colunas podem sobrepor-se para $h=h_0$
devido ao tamanho do passo. A prova matricial da janela completa
não depende deste cálculo restrito.

## 6. Suportes desconexos a distâncias arbitrárias

Há também um teorema com os dois blocos infinitos. Ponha $b=169/50$,
$L\ge b$, $d=L+1$ e
$$
 0<h\le e^{-(490+d)}.
$$
Seja $I\subset[0,L]$ **qualquer** subintervalo de comprimento $b$.
Para o cruzado $C$ entre $I$ e $[L,L+h]$ vale incondicionalmente
$$
 \boxed{\|A_I^{-1/2} C\|^2\le d/2+10^{-3},\qquad
 W[f\oplus g]\ge 2^{-537}(\|f\|^2+\|g\|^2)}                 \tag{11}
$$
para $f,g$ no domínio de forma de cada bloco. O passo $h_0(L)$
da M195 satisfaz a condição, pois $48d^2>490+d$ para $d\ge219/50$.
A cota inclui o caso adjacente, quando $I$ termina em $L$.
O espaço omitido $[0,L]\setminus I$ fica fixado em zero.

**Demonstração.** No suporte antigo vale $A_I\succeq2^{-536}I$
pela M195 e invariância por translação. As saídas das translações
ativas do cruzado são disjuntas. De fato, entre $\log q<\log q'$
relevantes há distância pelo menos $1/q'\ge e^{-(L+h)}>h$.
Só entram deslocamentos em um intervalo de extensão no máximo $b+h$
contido em $[0,L+h]$. Para $0\le r\le s$, a soma por partes dá
$$
 \sum_{r\le\log q\le s}\frac{\Lambda(q)}q
 \le4\log2\,(1+s-r).
$$
Usamos $\psi_0(x)=\sum_{q\le x}\Lambda(q)\le4(\log2)x$.
Para verificar esta constante, as potências em $(m,2m]$
contribuem com logaritmo total no máximo $\log\binom{2m}m$
pela fórmula dos expoentes de primos no fatorial. Some nas faixas
diádicas até a menor potência de dois que majorar $x$.
Assim a soma dos quadrados dos pesos ativos é no máximo
$4d(\log2)(1+b+h)<13d$, inclusive quando contatos são parciais.
A norma da parte restante é limitada por
$\pi/2+\sqrt{bh}(1+2e^{d/2})<1{,}6$ por Carleman e pela cota de
núcleo regular, usando $G(s)\le1+1/(2s)$ e a distância à junção.
Este majorante em $h=e^{-490-d}$ decresce com $d$.
Segue $\|C\|^2\le(\sqrt{13d}+1{,}6)^2<20d$.

Na projeção espectral de $A_I$ acima de 40 o custo é, portanto,
no máximo $d/2$. Seja $P=\mathbf1_{(0,40]}(A_I)$. O argumento de
Duhamel e dominação de [M195, §3](../NUMERIA_V186_M195/RESOLVENT.md)
aplica-se com o mesmo tempo $9/16$ e a mesma massa 45.
Para $u=Pu$ unitário,
$$
 \|u\|_\infty^2\le
 \exp\big((9/8)(40+6+45)\big)\frac9{2\pi}<e^{103}.
$$
Para estimar $C^*u$ a distância $v$ da nova extremidade esquerda,
o custo da convolução de $G$ é no máximo
$b+\tfrac12\log((b+v)/v)$ vezes $\|u\|_\infty$. O do polo é
no máximo $4e^{d/2}\|u\|_\infty$, integrando $2e^{s/2}$ em
$0\le s\le d$. As translações custam no máximo
$8(\log2)e^{d/2}\|u\|_\infty$ pela soma por partes de
$\sum_{q\le e^d}\Lambda(q)/\sqrt q$ com a mesma cota de Chebyshev.
Integrando no intervalo $0<v<h$ com $x=\log(1/h)$, obtemos
$$
 \|P C\|^2\le e^{103} h\left(10e^{d/2}+6+x/2\right)^2.
$$
Aqui $4+8\log2<10$, $b+h<4$ e a média do quadrado de
$\log(h/v)$ é 2. A expressão decresce em $x\ge490+d$.
Além disso $10+(6+(490+d)/2)e^{-d/2}<40$, testando o menor $d$.
Só neste bloco baixo usamos o piso da M195. O custo fica abaixo de
$1600\cdot 2^{536}e^{-387}<10^{-3}$. Os custos somam por
ortogonalidade espectral. Reservando metade da energia antiga,
Young deixa na faixa pelo menos $x-7-2(d/2+10^{-3})>1$,
pois $d_h\ge x-7$ por [M194, §3](../NUMERIA_V186_M194/SYMBOL.md).
Isso prova (11).

O enunciado permite qualquer separação entre os dois blocos. Aplicá-lo
em várias posições e somar orçamentos da mesma faixa repetiria um
débito e tampouco cobriria os cruzados entre intervalos antigos.
O resultado não permite tal colagem.

## 7. Cálculo dirigido e testes

[arithmetic196.py](arithmetic196.py) usa Python 3.12 e python-flint
0.9.0 com 384 bits. A aritmética de decisão usa Arb e Acb. Os pares
`lo`, `hi` são extremos diádicos consecutivos de malha $2^{-192}$
ou o zero exato. A função `validate` verifica relações racionais
e escopo. A regeneração faz também as verificações internas abaixo.

* **Zero e constante.** `acb.zeta_zero(1)` propõe uma célula de largura
  $2^{-256}$. São verificados sinais reais opostos de $\xi$ sobre a reta
  crítica nas pontas. A função é real ali pela equação funcional.
  Em um zero da célula, a derivada de $\xi$ é o prefator de $\zeta$
  vezes $\zeta'$ que a série Acb de ordem um envolve em toda a célula.
  O módulo é maior que $0{,}00138271$, logo o zero é simples.
  A célula contém uma ordenada próxima de $14{,}13472514$ e dá
  $K(i\gamma)>0{,}01069976$. A constante de contração de (3) é
  menor que $0{,}481$. Não se precisa de uma contagem completa
  dos zeros nem de RH.
* **Diagonal.** A avaliação da fórmula de [M195, §7](../NUMERIA_V186_M195/ARITHMETIC_DEFICIT.md)
  usa $\sum_{j\ge0}s_j^{-2}=\zeta(2,1/4)/4$ e subtrai
  $\sum_{j\ge0}e^{-s_j\ell}s_j^{-2}$. A cauda desta última após
  72 termos é limitada por série geométrica. Obtemos
  $0{,}08315552<S<0{,}08315553$.
* **Nós.** O crivo cobre as potências até 17 milhões, além do
  sucessor necessário para $T=15$. Três sequências ordenadas de
  entradas, centros e saídas são intercaladas com confirmação
  intervalar de cada separação. O cálculo de $P$ por somas prefixas
  usa os pesos e os pesos vezes $\log q$ em cada sequência.
  Para $D$ somamos a série de $J_*$ com razão majorada por
  $e^{-2(R-\ell)}$ e cauda abaixo de $2^{-244}$. O programa
  verifica os sinais de $D$ e $B_0$ nos nós e a desigualdade
  ponderada de Cauchy–Schwarz para cada custo. O novo código não
  consulta os registros antigos para escolher os resultados.
* **Intervalo contínuo.** Entre duas quebras de $P$ em $[10,15]$,
  a parte afim é exata, $B_0$ é convexa e sua corda paga erro no
  máximo $He^{b/2}(b-a)^2/32$ em $[a,b]$. Subtraímos na extremidade
  inferior o limite uniforme $J_*(10)<8\cdot10^{-11}$.
  Nos 1327825 painéis obtivemos
  $-0{,}04432<D(R)<0{,}03800$. O piso de $S-|D|$ supera
  $0{,}0388372$ no espaço dos dois retângulos de norma unitária,
  para todas as separações $10\le R\le15$. A varredura separada
  só com primos, pela desigualdade (8) da M195, dá
  $B_{\rm pr}>0{,}82076512$ em $[\ell,15]$. Entre os 234852
  centros a menor margem ocorre em $p=1863509$.
* **Faixas.** As integrais de (10) são particionadas nas entradas
  e saídas de cada átomo. Em cada trecho de tamanho $v$, os termos
  exponenciais e todos os produtos são integrados por
  $\operatorname{expm1}(kv/2)/(kv/2)$ com valor 1 em $k=0$.
  Após 56 termos, a cauda é majorada por
  $e^{-s_{57}(L-\ell)}/(s_{57}(1-e^{-2(L-\ell)}))$.
  Se o erro uniforme é $E$ e o majorante da soma truncada é $M$,
  cobramos $E(2M+E)$ no quadrado. Outra conta integra diretamente
  o comprimento da interseção de cada deslocamento com a faixa.
  `remote_constants` confere as constantes de (11).

| $T$ | Nós | $B_0>0$ | $D>0$ | $A(T)$ | $\mathcal C_+(T)$ | $\mathcal C_-(T)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 11201 | 5915 | 5910 | 0,108430129 | 0,018227567 | 0,014010060 |
| 13 | 172567 | 88631 | 88626 | 0,132410036 | 0,024451369 | 0,020145035 |
| 14 | 435767 | 196201 | 196196 | 0,139049081 | 0,026372203 | 0,022097884 |
| 15 | 1106337 | 475911 | 475906 | 0,145945760 | 0,028029086 | 0,024036030 |

Os decimais da tabela estão arredondados. Os resultados sobre
retângulos e centros de primos têm alcance finito. As conclusões
assintóticas decorrem das identidades analíticas das seções 1 a 4.
