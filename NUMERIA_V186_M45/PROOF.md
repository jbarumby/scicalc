# M45 · Correção do resolvente até a quarta ordem

## Escopo e dependências

O enunciado vale para as linhas com status pass em sector-0.json e sector-1.json. Em cada paridade $p$ e para cada tamanho $h$ aprovado, sejam $E_h$ os índices $0\le j<h$ e $Q_J$ os índices $j\ge J=600$, com grau de Legendre $n=2j+p$. Na soma ortogonal desses espaços o piso físico é o campo physical. O campo Schur é o piso após eliminar a cauda infinita. A conclusão vale para todas as direções nesse espaço. Os índices $h\le j<600$ continuam excluídos.

Fixamos a forma física, a largura racional $a$, a normalização de Fourier e o domínio logarítmico de [M31](https://github.com/jbarumby/scicalc/blob/bc5d9f910e9d4706a1c01ccd66f6e5ccff649d90/NUMERIA_V186_M31/PROOF.md) e S37. A prova a seguir usa os lemas de montagem de M31 e substitui a estimativa do inverso da cauda. Não usa a identidade com S30, a hipótese de Riemann ou os ganhos de dilatação P93V86.

Escrevemos $W=K^*\alpha K-A+P$, com $K$ a isometria cosseno ou seno no semieixo, de fator $1/\sqrt\pi$, $\alpha(t)=\Re\psi(1/4+it/2)-\log\pi$, $P$ o polo assinado e $A$ a soma das translações com extensão por zero. Sejam $H,C,T$ a cabeça, o cruzado da cabeça para a cauda e a forma de cauda. Usamos os 13 termos $q=r^k\le23$ e peso $\log(r)/\sqrt q$ em cada sentido.

## 1. Inversão na cauda

No espaço de cauda, $U=K|_{Q_J}$, $X$ é multiplicação por $t^{-2}$ e $B=U^* X U$ como forma. Na base $e_n=\sqrt{(2n+1)/(2a)}P_n(x/a)$, a primitiva que se anula em $-a$ satisfaz
$$
I e_n=u_n e_{n+1}-v_n e_{n-1},\qquad
u_n=\frac a{\sqrt{(2n+1)(2n+3)}},\quad
v_n=\frac a{\sqrt{(2n+1)(2n-1)}}.
$$
Todo vetor de cauda tem média zero, logo a primitiva se anula também em $a$. Por Plancherel, $B=I^*I$ na cauda e é limitado. Ponha $D_{jj}=b_n=2(u_n^2+v_n^2)=4a^2/((2n-1)(2n+3))$. A diferença $D-B$ é a soma de
$$
v_{2J+p}^2 |f_J|^2,\qquad |u_n f_j+v_{n+2} f_{j+1}|^2,\quad j\ge J.
$$
Seja $R$ a soma da parcela da borda esquerda e de todas as ligações cujas duas pontas estão em $[J,F)$, com $F=6000$. A ligação entre 2999 e 3000 agora está incluída. A ligação que alcança 6000 é removida inteira. Portanto $0\preceq R\preceq D-B$.

Para $s>0$ escreva $P_s=(D+sI)^{-1}$, $Y_s=P_s^{1/2} R P_s^{1/2}$. Pela caracterização variacional do inverso,
$$
U^*(X+sI)^{-1}U\succeq (B+sI)^{-1}\succeq(D+sI-R)^{-1}.
$$
De fato, no supremo de $2\Re\langle Uf,g\rangle-\|(X+sI)^{1/2}g\|^2$ basta restringir $g$ aos vetores $Uz$. O primeiro termo quadrático resultante é o de $B+sI$ e o ótimo é $z=(B+sI)^{-1}f$. A segunda desigualdade inverte a ordem entre operadores estritamente positivos. Como $R\preceq D$, temos $0\preceq Y_s\preceq \|D\|/(\|D\|+s)I$. Logo
$$
(D+sI-R)^{-1}\succeq P_s+\sum_{k=1}^m P_s(RP_s)^k.
$$
A diferença é $P_s^{1/2}Y_s^{m+1}(I-Y_s)^{-1}P_s^{1/2}\succeq0$. O argumento não exige comparar potências de matrizes não comutantes em ordem de Löwner. Primeiro se retira a parte descartada de $D-B$ e só então se expande o inverso.

Subtraindo $(1+s)^{-1}I$ e integrando com fator $1/2$ obtemos
$$
U^*\log(t)U \succeq -\tfrac12\log D+Z_m,\qquad
Z_m=\tfrac12\sum_{k=1}^m\int_0^\infty P_s(RP_s)^k\,ds.
$$
Integramos primeiro sobre intervalos compactos de $(0,\infty)$. Pela identidade escalar do logaritmo, o módulo do integrando já integrado e truncado no lado de $X$ é majorado por $|\log X|$. Há integrabilidade na frequência baixa pela primitiva e na alta pelo domínio da forma. No lado de $D$ usa-se convergência monótona, pois $b_n<1$. Os termos de correção são positivos, têm suporte finito e decaem como $O(s^{-k-1})$. Cada ordem fornece um minorante válido sem estimar o resto por um erro de sinal desconhecido.

## 2. Avaliação dirigida

Como $R$ é tridiagonal, o termo de ordem $k$ tem semilargura de banda $k$. Para caminhos $i_0,\dots,i_k$ em $[J,F)$ com saltos de módulo no máximo 1, a contribuição na posição $(i_0,i_k)$ é
$$
\frac12 \left(\prod_{r=1}^k R_{i_{r-1},i_r}\right)
I(x_0,\dots,x_k),\quad
I=\int_0^\infty\prod_{r=0}^k(s+x_r)^{-1}\,ds,\quad x_r=D_{i_r i_r}.
$$
A integral é simétrica. Ordenando os índices, se as extremidades são iguais, todos os argumentos valem $x$ e o resultado é $1/(kx^k)$. Para dois valores distintos usamos $\log(x_0/x_1)/(x_0-x_1)$. Nos demais casos a diferença de frações dá
$$
I=\frac{I(x_1,\dots,x_k)-I(x_0,\dots,x_{k-1})}{x_0-x_k}.
$$
Cada caminho é somado uma vez por entrada do triângulo superior. O código usa aritmética de bolas inclusive nas diferenças próximas de zero. Um teste independente compara a soma de ordem quatro com integração validada em seis coordenadas pela mudança $s=b_{2J+p}(1-y)/y$.

## 3. Cota espacial e piso da cauda

Para cada uma de 32.768 células espaciais usamos os 26 deslocamentos de S37. Aritmética dirigida determina a parte inteira de cada salto e a ordem de todos os seus limiares fracionários. Para cada termo, o coeficiente inteiro é o teto superior do peso multiplicado por $2^{48}$. Para cada célula $i$, $r_i(w)$ é o máximo da soma inteira de pesos transladados nos 27 intervalos delimitados pelos limiares, com peso zero fora da janela. Os limiares individuais são irrelevantes para a desigualdade quase em toda parte.

Começamos repetindo oito vezes cada peso autenticado da S37. Em 32 iterações normalizamos $r_i(w)+2^{48} w_i$ pelo maior valor do vetor, multiplicamos por $2^{40}$ e arredondamos para o inteiro mais próximo. A prova usa apenas a positividade dos pesos finais e a verificação exata de
$$
c=\max_i r_i(w)/(2^{48}w_i).
$$
O teste de Schur com esse peso dá $\|A\|\le c$ pela simetria das translações. A iteração não precisa convergir. A nova cota substitui a anterior e inclui 23 uma vez.

Pela mesma estimativa de Binet, Cauchy–Schwarz e polo de M31,
$$
d_j=-\tfrac12\log b_n-\log(2\pi)-2b_n-\sqrt{b_{2J+p}}/3-c-\pi_J,
$$
onde $\pi_J$ é zero no par e $4ae^a(a/2)^{4J}/((2J)!)^2$ no ímpar. Segue, já que $d_j$ cresce,
$$
T\succeq D_m\oplus d_F I,\qquad
D_m=\operatorname{diag}(d_J,\ldots,d_{F-1})+Z_m\succeq d_J I.
$$
Arb verifica $d_F>d_J>0$. A inversão vale em ordem de formas pelo mesmo argumento variacional. Calculamos o Gram com $D_m^{-1}$ mediante fatoração por bandas $LDL^*$, substituição direta e pesos inversos das raízes dos pivôs. Todos os pivôs têm limite inferior positivo.

## 4. Certificação em todas as direções

A montagem física usa até 54 modos, graus no máximo 107. A correção por potências inversas da digama até ordem 20 continua com cruzado nulo pois $107+40<1200$. A norma do resto $\epsilon$ usa transição em 500. O polo da cabeça é assinado, o polo cruzado tem majorante $\rho$ e o polo de cauda entra em $\pi_J$. Conservamos as linhas assinadas $V$ do logaritmo menos as translações entre 600 e 5999. O Gram restante $G_A$ é obtido por Parseval, subtraindo as linhas 0 a 5999 do Gram espacial total. $G_L$ usa os 20 termos angulares da S44 a partir do grau $12000+p$. A prova desses controles está em M31 e nas entradas S37, S41 e S44.

Para $\nu>0$ e $y=1/64$, as duas desigualdades de Young de M31 dão
$$
C^*T^{-1}C\preceq G_m=(1+\nu)\left[V^*D_m^{-1}V+
\frac{(1+y)G_A+(1+1/y)G_L}{d_F}\right]
+(1+1/\nu)\frac{(\epsilon+\rho)^2}{d_J}I.
$$
A comparação M31 conserva os dois blocos tridiagonais anteriores e recompõe o Gram angular com 48 modos e 896 bits. Este detalhe importa porque o majorante angular depende da dimensão e da precisão. Os novos casos usam 54 modos a 1024 bits. A regra de corte e a forma física são as mesmas. Cada comparação verifica a interseção dos três quocientes da referência com os intervalos arquivados no vetor diádico exato.

Para cada prefixo aprovado, a Cholesky dirigida por blocos de até 16 da S43 testa $H-G_m-\delta I$ com deslocamento diádico estritamente positivo. Completando o quadrado como em M31, o piso para a forma física é
$$
\frac{\min(\delta,d_J)}{(1+\sqrt{\|G_m\|_\infty/d_J})^2}.
$$
A soma máxima de módulos por linha limita a norma espectral do majorante simétrico. O percentual de queda do débito num vetor fixo é um diagnóstico separado e nunca é subtraído de qualquer matriz. Um quociente negativo de $H-G_m$ mostra a limitação do minorante usado, sem implicar negatividade de $W$.

## 5. Escolha do parâmetro de Young

Os primeiros cinco casos mantêm $\nu=2^{-8}$. No último caso, quartic_balanced, reutilizamos exatamente o Gram da quarta ordem com a cota espacial refinada e mudamos somente $\nu$ para $2^{-32}$. A desigualdade
$$
\|b+e\|^2\le (1+\nu)\|b\|^2+(1+1/\nu)\|e\|^2
$$
é válida para qualquer valor positivo desse parâmetro. A sobra é $\|\sqrt{\nu}\, b-e/\sqrt{\nu}\|^2$. O fator do erro cresce de 257 para 4294967297. O novo cálculo o aplica à soma das cotas de digama e do polo antes de certificar a matriz. O ganho na parcela principal é testado novamente em todos os prefixos de 44 a 54. O ajuste foi selecionado após inspecionar os primeiros resultados, sem hipótese de otimalidade.
