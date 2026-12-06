# Auditoria matemática da Gram V88 e da cabeça reduzida V89

A Gram V88 pertence à largura racional de 23, à tabela V86 autenticada e às três bandas refinadas 68, 175 e 424. O ZIP de 94.588 bytes tem SHA-256 27c4071215ac4f4ba4a3b9883ecf0506e1da55f4031af7071aad6667a8657747, igual ao digest oficial do artefato 15909734347, associado ao commit dcdf0be7fed23385cd7c60e50583be86f23b7e55. As quatro matrizes projetadas do artefato foram restauradas a partir de seus extremos diádicos. A fatoração intervalar refeita a 512 bits reproduziu os quatro pisos publicados nas casas exibidas. A verificação usou os recintos autenticados da V88. [Proveniência](evidence/v88-provenance.json) · [Run V88](https://github.com/jbarumby/scicalc/actions/runs/47467087330)

## Interpolação em espaço de Hilbert

Fixe uma paridade. Use o núcleo real $k_t(x)=\cos(tx)/\sqrt\pi$ no setor par e $k_t(x)=\sin(tx)/\sqrt\pi$ no ímpar, com $x\in[-a,a]$. Nessa convenção, $\langle k_t,f\rangle$ é a transformada em frequência positiva com medida $dt$ e fator $1/\sqrt\pi$, após retirar a fase constante do setor ímpar. Para cada banda refinada $J$ de comprimento $\ell$ e centro $m_J$, o vetor de momento é

$$
w_{J,j}=\int_J d_J(t)(t-m_J)^j k_t\,dt,\qquad j=0,1,2,3.
$$

A V88 usa 40 nós racionais distintos por banda, totalizando 120 nós. Se $x_\nu=t_\nu-m_J$ e $L_\nu$ é o polinômio cardeal de Lagrange em coordenadas centradas, o peso $\int_J d_J(t)(t-m_J)^j L_\nu(t-m_J)\,dt$ é racional. O programa integra exatamente cada potência sobre as subcélulas de malha $1/1024$ e verifica as identidades para todos os monômios de grau 0 a 39, incluindo momentos ímpares com sinal.

Aplique o resto escalar de Lagrange a $\langle y,k_t\rangle$ para todo vetor real unitário $y$. Como $\|k_t^{(40)}\|\le\sqrt{2a/\pi}\,a^{40}\le 2a^{40}$ e todos os fatores $|t-t_\nu|$ são menores ou iguais a $\ell$, a diferença entre $w_{J,j}$ e a combinação finita $v_{J,j}=\sum_\nu b_{J,j,\nu}k_{t_\nu}$ tem norma no máximo
$$
\varepsilon_{J,j}=2\,\mathrm{massa}(J)(\ell/2)^j(a\ell)^{40}/40!.
$$
O valor absoluto de $(t-m_J)^j$ entra nessa cota, sem alterar o sinal do peso na montagem. O supremo pelas funcionais unitárias demonstra a mesma desigualdade em norma de Hilbert. Toda projeção ortogonal $Q_n$ preserva esse teto de erro. [Interpolação e replay V88](../NUMERIA_P93V88/gram.py)

## Recorrência, Gram e mudança de base

O produto de dois núcleos é
$$
\langle k_t,k_s\rangle=
\frac{\sin(a(t-s))}{\pi(t-s)}
+(-1)^p\frac{\sin(a(t+s))}{\pi(t+s)},
$$
com valor contínuo $a/\pi$ no primeiro termo quando $t=s$. A coordenada de $k_t$ no modo de Legendre $\phi_n$ da mesma paridade é $(-1)^{\lfloor n/2\rfloor}\sqrt{2a(2n+1)/\pi}\,j_n(at)$. A recorrência trabalha no ponto médio diádico exato de $at$. Na parte oscilatória, a forma quadrática dependente de $(2n+1)/(at)$ controla a propagação dos erros. Depois da transição, a recorrência é substituída por razões enclausuradas por frações contínuas. A incerteza do argumento real é coberta por $|j_n'|\le1/2$, deduzido ao derivar a integral de Legendre. [Recorrência dirigida](../NUMERIA_P93V40/bessel_energy.py)

Para $Y_n$ com colunas $Q_n w_i$, a Gram exata $G_n=Y_n^*Y_n$ é a Gram bruta menos a soma dos produtos das coordenadas nos primeiros $n$ modos. Para as aproximações $v_i$, a correção por entrada usa $\varepsilon_i\|v_j\|+\varepsilon_j\|v_i\|+\varepsilon_i\varepsilon_j$. A fórmula vale tanto para a Gram bruta quanto para cada Gram projetada. Se a Cholesky intervalar garante pivôs positivos, o fator real exato $L_n$ com $G_n=L_nL_n^*$ existe, e $\lambda_{\min}(G_n)\ge1/\|L_n^{-1}\|_F^2$. O artefato fornece recintos de $G_n$ e pisos dos pivôs. O fator e seu inverso são reconstruídos em Arb quando usados em produtos novos.

A base ortonormal exata é $U_n=Y_n L_n^{-*}$. Assim, para uma forma $A$ com recintos em coordenadas brutas, o transporte é
$$
U_n^*AU_n=L_n^{-1}(Y_n^*AY_n)L_n^{-*}.
$$
Os produtos e resoluções devem usar os recintos do fator exato. Um erro de forma aplicado antes da mudança de base pode aumentar em até $\|L_n^{-1}\|^2$. A avaliação pontual pode limitar a diferença entre $F(Q_n w_i)(t)$ e $F(Q_n v_i)(t)$ por $\sqrt{2a/\pi}\,\varepsilon_i$. Depois do transporte por $L_n^{-*}$, a norma unitária da base exata permite deduzir diretamente os limites de quadratura sem pagar de novo o condicionamento da Gram. [Cholesky e pesos](../NUMERIA_P93V88/gram.py)

Se $\widetilde U_n$ usa as combinações finitas $Q_n v_i$ e o mesmo fator exato de $U_n$, a diferença de operadores satisfaz $\|U_n-\widetilde U_n\|^2\le\sum_i\varepsilon_i^2/\lambda_{\rm inf}(G_n)$. A comparação em frações exatas com os dados V88 dá $\delta_n=5\cdot10^{-33}$ para $n=600$ e $\delta_n=4\cdot10^{-32}$ para $n=3675$, nas duas paridades. Para qualquer operador limitado $A$, a identidade quadrática limita o erro de usar $\widetilde U_n^*A\widetilde U_n$ em lugar de $U_n^*AU_n$ por $\|A\|\delta_n(2+\delta_n)$. A propagação é válida para formas assinadas.

## Débito ordinário e sinais

Nos blocos ordinários, defina $O=\sum_i k_i F^*m_{d_i}F$. A comparação da V88, $O\preceq \max_i(k_i-1)\sum_i \frac{k_i}{k_i-1}F^*m_{d_i}F$, é exata porque os multiplicadores são positivos. A cota de 58,62285224994816 segue desse limite global e das estimativas por direção. Ela é um teto da norma, insuficiente para decidir o sinal da diferença com a identidade de coeficiente 2.

A matriz ordinária sobre $U_{600}$ é o integral dos produtos das transformadas de duas direções, com os pesos constantes por célula. Os produtos de entradas distintas podem ter qualquer sinal. Para uma célula de comprimento $h$ e massa $m$, GL de ordem $q$ aplicado a dois vetores exatos unitários admite o limite de erro
$$
2m\,\frac{2a}{\pi}\,\frac{(ah)^{2q}}{(2q)!}.
$$
De fato, a $k$-ésima derivada de cada transformada normalizada tem módulo até $\sqrt{2a/\pi}\,a^k$. Leibniz e Taylor até grau $2q-1$ dão a cota escrita, usando a positividade dos pesos e a massa comum da integral e da regra. Essa estimativa cobre o erro analítico em cada célula com densidade constante. Ela é adicionada aos recintos aritméticos dos valores nos nós. Para retirar a parte de Legendre de cada combinação finita, subtraia as coordenadas já projetadas multiplicadas pelas transformadas dos modos com suas fases. A mesma construção vale para um produto misto com uma função de Legendre e para as células excepcionais refinadas. [Débitos V87](../NUMERIA_P93V87/REFINED.md)

## Cabeça reduzida e continuidade da montagem

Seja $L$ a projeção sobre $P_{600}\oplus\operatorname{ran}U_{600}$ e $Q_L=I-L$. No modelo da V87, $D_X$ é a Gram excepcional refinada e $Q_LD_XQ_L\preceq\rho_4 I$. Para $\eta>0$,
$$
D_X\preceq
(1+\rho_4/\eta) L D_X L+(\rho_4+\eta)Q_L.
$$
Para provar isso, use Cauchy–Schwarz no bloco cruzado com custo $\eta$ no complemento. A positividade de $D_X$ dá $D_XQ_LD_X\preceq\rho_4 D_X$, pois $\|Q_LD_X^{1/2}\|^2=\|Q_LD_XQ_L\|$. A cota escalar $c$ da cauda já inclui $\rho_4+\eta$ e o custo ordinário complementar.

No corte exterior de 3.675 modos mais os momentos, a compressão da cabeça suficiente ao espaço de teste $U=U_{600}$ é
$$
H_U= (2-\varepsilon-b_{\rm polo})I
+U^*K_T U
+2(-1)^p(U^*v)(U^*v)^*
-U^* O U
-(1+\rho_4/\eta) U^*D_XU
-(\gamma+b_{\rm borda})(U^*e)(U^*e)^*
-\sum_i b_i\,U^*G_i U.
$$
Aqui $K_T$ contém o símbolo assinado até 4500, $v$ é a projeção de $e^{x/2}$ na paridade, $e$ representa a avaliação de borda, e $b_{\rm polo}$, $b_{\rm borda}$ e $b_i$ são os débitos da eliminação exterior. A dedução $c(I-L)$ é nula nessa compressão. Em contraste, os vetores $U_{3675}$ são a base a acrescentar à cabeça de Legendre completa. Para eles, em geral, a dedução escalar e as duas projeções $L$ dos débitos ordinário e excepcional precisam ser montadas.

Os futuros pilotos de 200 e 400 modos podem usar $P_m\oplus\operatorname{ran}U_{600}$, com $m=200,400$. Para a cabeça completa de Legendre acrescida de $U_{3675}$, ponha $C$ igual às coordenadas de $P_{3675}U_{600}$ nos modos de Legendre e $R=L_{3675}^{*} L_{600}^{-*}$. Nas coordenadas da cabeça, a inclusão de $U_{600}$ é a matriz de colunas $Z=\binom{C}{R}$, pois $U_{600}=P_{3675}U_{600}+U_{3675}R$. Logo $L$ nessa base é o projetor dos primeiros 600 modos mais $ZZ^*$. Isso preserva o espaço de localização quando são acrescentados modos. Também identifica os blocos mistos em que a localização atua fora das primeiras 600 coordenadas.

Uma cota escalar superior para a correção externa pode ser debitada para testar positividade por um minorante adicional. Se esse teste ficar negativo, um quociente com recintos dos termos dirigidos da cabeça pretendida ainda é necessário para atribuir a obstrução a ela. Uma margem positiva em 12 dimensões é condição necessária para a positividade da cabeça suficiente escolhida e deixa em aberto os acoplamentos com os demais modos. Um quociente negativo dirigido nessa cabeça excluiria a estratégia suficiente em questão. A positividade da forma de Weil na janela de 23 exige as duas cabeças completas e seu verificador final.

## Acoplamentos que a cabeça reduzida deixa em aberto

Para um modo de Legendre $\phi$ e uma direção acrescentada $u$, os recintos de $\langle F(L\phi),k_i d_i F(Lu)\rangle$ dão as entradas ordinárias assinadas. Use a mesma projeção $L$ na parcela excepcional. O bloco entre os intervalos de frequência ordinários e excepcionais, quando aparece na Gram do operador comprimido, usa o núcleo
$$
K_L(t,s)=\langle k_t,k_s\rangle
-\sum_{j<600}F\phi_j(t)F\phi_j(s)
-\sum_{j<12}Fu_j(t)Fu_j(s).
$$
A disjunção dos intervalos elimina produtos cruzados no próprio multiplicador em frequência. A Gram após projetar o espaço físico ainda contém $K_L(t,s)$ entre intervalos distintos. As cotas separadas da V87 permitem somar os limites das duas parcelas positivas sem avaliar toda essa Gram. Um refinamento que use o acoplamento entre as parcelas deve conservar as duas subtrações do núcleo.

Para o Schur exterior, $P_N'$ contém $P_N$ e $L$. O complemento $Q_N'$ é subespaço de $Q_N$ e as cotas de concentração, polo e borda continuam válidas. As parcelas localizadas e $c(I-L)$ têm bloco cruzado nulo nesse corte. Aumentar $\eta$ reduz o fator $1+\rho_4/\eta$ do débito excepcional e aumenta o custo de cauda $\rho_4+\eta$. O acoplamento exterior depende dessa troca pelo piso $\mu$. Uma escolha nova de $\eta$ exige reavaliar ambos os lados com a mesma projeção $L$.
