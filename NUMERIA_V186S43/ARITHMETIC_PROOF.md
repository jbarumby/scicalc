# Deslocamento aritmético e acoplamento angular

## Convenções

Escreva \(I=[-1,1]\), \(S_y f(x)=\widetilde f(x-y)\) para \(x\in I\), com extensão por zero \(\widetilde f\), e \(\phi_n=\sqrt{(2n+1)/2}\,P_n\) em \(L^2(I,dx)\). A mudança de variáveis unitária do intervalo físico \([-a,a]\) para \(I\) leva a translação de \(\log q\) a \(y_q=\log q/a\). Usamos a largura racional da S37 preservada pela S42.

O termo aritmético da S42 subtrai \(A=\sum_q \kappa_q(S_{y_q}+S_{-y_q})\) da cabeça física, com \(\kappa_q=\log p/\sqrt q\) quando \(q\) é potência de \(p\). Os treze valores de \(q\) vão de \(2\) a \(23\). A mudança de sinal de \(A\) para \(-A\) muda o sinal do deslocamento e preserva seu Gram.

O operador diferencial angular é \(\mathcal L=-\partial_x((1-x^2)\partial_x)\) e \(\mathcal L P_n=\lambda_nP_n\), \(\lambda_n=n(n+1)\). A matriz de uma translação positiva antes da normalização é
\[
R_{nm}(y)=\int_{y-1}^{1}P_n(x)P_m(x-y)\,dx,\qquad 0<y<2 .
\]
A convolução inteira da S42 fornece exatamente os coeficientes racionais de \(R_{nm}\) como polinômio em \(y\). A reflexão dá a entrada de \(S_{-y}\) com fator \((-1)^{n+m}\) em relação a \(S_y\). Assim, a entrada de \(S_y+S_{-y}\) é \(u_nu_m R_{nm}(y)\) na mesma paridade e zero na paridade oposta, onde \(u_n=\sqrt{2n+1}\).

## Identidade de deslocamento

Defina \(f=P_m(x-y)\), \(g=P_n(x)\), \(w=1-x^2\) e \(w_y=1-(x-y)^2\). Aplique as equações de Legendre de \(f\) e \(g\) no intervalo aberto de sobreposição e integre por partes nesse intervalo. Isso evita tomar derivadas clássicas através dos saltos da extensão por zero. O resultado é
\[
(\lambda_n-\lambda_m)R_{nm}(y)
 = [g w_y f'-f w g']_{y-1}^{1}
   +\int_{y-1}^{1}(y^2-2yx) f'(x)g'(x)\,dx .
\]
O termo de borda é \(y(2-y)(P_m'(1-y)+(-1)^m P_n'(y-1))\). Quando \(n,m\) têm a mesma paridade, isso se reduz a \(y(2-y)(P_m'(1-y)-P_n'(1-y))\). Depois de somar as potências primas, a borda numa seção finita de qualquer paridade é exatamente \(uv^\top-vu^\top\), com
\[
v_n=u_n\sum_q \kappa_q y_q(2-y_q)P'_n(1-y_q).
\]
O posto é no máximo dois independentemente do número de translações. Na largura histórica, os menores de graus \(0,2\) e \(1,3\) dão posto dois para as respectivas paridades assim que esses graus entram na seção. Os recintos diádicos de suas entradas não diagonais excluem zero em ARITHMETIC_DISPLACEMENT.json. Esta afirmação envolve as seções finitas. A sequência \(u_n\) não pertence a \(\ell^2\).

Ponha \(D_{i n}=2i+1\) se \(i<n\) e \(n-i\) é ímpar, e zero nos demais casos, de modo que \(P'_n=\sum_i D_{in}P_i\). Defina \(X_{i+1,i}=(i+1)/(2i+1)\) e \(X_{i-1,i}=i/(2i+1)\) para os coeficientes de \(xP_i\). Para cada translação, a parte integral da identidade tem a forma
\[
D^\top(y^2 R(y)-2yX^\top R(y))D.
\]
Para agregar os termos, use \(M_j=\sum_q\kappa_q y_q^j R(y_q)\) para \(j=1,2\) e obtenha \(D^\top(M_2-2X^\top M_1)D\). Faça a normalização e a seleção de paridade após as contrações. O produto \(X^\top M_1\) usa entradas intermediárias de paridades mistas. A orientação de \(R\) mantém a variável deslocada na coluna.

O termo diferencial interior tem posto infinito no domínio comum de funções de teste. Para uma translação isolada, em qualquer intervalo aberto onde tanto \(x\) quanto \(x-y\) são interiores a \(I\), vale
\[
[\mathcal L,S_y]f(x)=(2xy-y^2)f''(x-y)+2y f'(x-y).
\]
Para a soma de translações, fixe um deslocamento \(y\) de coeficiente não nulo e escolha uma vizinhança de um ponto \(s\) no domínio de sobreposição com \(x=s+y\). Exclua os finitos valores de \(s\) em que uma translação leve \(s\) ou \(-s\) a um extremo de \(I\), em que uma outra translação de \(-s\) coincida com \(s+y\), ou em que o coeficiente de \(f''\) se anule. Tome a vizinhança pequena o suficiente para separar a imagem selecionada de todas as concorrentes. Funções suaves não nulas em subintervalos disjuntos nessa vizinhança podem ser refletidas com o sinal da paridade desejada. Na imagem selecionada, o comutador age apenas pelo termo diferencial acima, com coeficiente principal distinto de zero. A unicidade da equação diferencial garante uma imagem não nula para cada função de suporte compacto. As imagens restritas têm suportes disjuntos, o que dá posto infinito nas duas paridades. Esta escolha também garante que as funções de teste e suas translações truncadas permaneçam no domínio comum.

Por exemplo, em \(y=1/2\) as matrizes racionais do deslocamento bruto têm postos \(4,8,12\) para as respectivas seções, nas duas paridades. O termo de borda tem posto dois nas mesmas seções. A identidade fornece um deslocamento estruturado com operadores de derivação, multiplicação e convolução. Uma aproximação de posto baixo para o interior exigiria uma cota separada.

## Gram aritmético

Para \(y,z\) com qualquer sinal, \(S_y^*=S_{-y}\) e
\[
(S_y^*S_z f)(x)=\mathbf 1_{J_{y,z}}(x) f(x+y-z),
\qquad J_{y,z}=I\cap(I-y)\cap(I-y+z).
\]
Daí \(A^*A\) é a soma exata dos produtos ponderados \(S_y^*S_z\). Há no máximo \(26^2=676\) pares ordenados. Na largura histórica, Arb separou 388 interseções não vazias, e a outra rota de integração identificou 27 segmentos de suporte com conjuntos ativos constantes. As duas rotas compararam 16 entradas na mesma largura a 512 bits. Cada integral em um segmento é de um polinômio, com grau \(n+m\), e usa Gauss–Legendre de ordem \(\lceil(n+m+1)/2\rceil\) com nós e pesos em Arb. A exatidão polinomial justifica a ausência de resto de quadratura nesse teste. Os 49 controles adicionais com translações racionais calculam os mesmos dois tipos de integrais exatamente com FLINT.

Para cada par não vazio, aplique a mesma fórmula de Green em \(J_{y,z}\) com \(\tau=y-z\) e \(f=P_m(x+\tau)\). O termo interior agora contém \(w-w_\tau=2\tau x+\tau^2\). Cada extremo tem duas parcelas separáveis, de modo que o termo de borda tem posto no máximo quatro por par. A representação por translações truncadas preserva os produtos entre termos aritméticos. As verificações de deslocamento do Gram cobrem 784 casos racionais.

Se \(P\) é uma projeção ortogonal e \(Q=I-P\), vale \(P A^*QAP=P A^*AP-(PAP)^*(PAP)\). Para uma faixa ortogonal obtém-se a diferença de duas projeções aninhadas. Isso permite extrair a massa de um bloco de cauda do Gram completo antes de aplicar um piso da cauda. Uma ordem de Löwner para o Gram do acoplamento físico deve incluir também os produtos mistos do termo aritmético com os termos arquimediano e polar. O Gram aritmético isolado não dá esse controle.

## Regras angulares e seus limites

Para a multiplicação por \(P_b\), as entradas são proporcionais às integrais de Gaunt
\[
\int_{-1}^{1}P_aP_bP_c\,dx
 =2\begin{pmatrix}a&b&c\\0&0&0\end{pmatrix}^{\!2}.
\]
Estas entradas obedecem à regra triangular e à condição \(a+b+c\) par. O comutador com \(\mathcal L\) multiplica cada entrada pela diferença dos valores de Casimir. O caso \(P_1=x\) dá a recorrência tridiagonal \(X\). Na base esférica, os operadores de subida e descida têm coeficientes \(\sqrt{(\ell\mp m)(\ell\pm m+1)}\) no subespaço de \(\ell\) fixo e comutam com o Casimir. A recorrência de derivação em Legendre usada em \(D\) foi conferida diretamente por polinômios racionais.

Para índices inteiros, o verificador calcula o símbolo \(6j\) pela fórmula fatorial de Racah. A identidade de reacoplamento é
\[
\left\langle ((j_1j_2)j_{12},j_3)JM \,\middle|\, (j_1,(j_2j_3)j_{23})JM\right\rangle
=(-1)^{j_1+j_2+j_3+J}\sqrt{(2j_{12}+1)(2j_{23}+1)}
\begin{Bmatrix}j_1&j_2&j_{12}\\j_3&J&j_{23}\end{Bmatrix}.
\]
Comparamos a fórmula com a expansão independente em quatro coeficientes de Clebsch–Gordan e somamos exatamente os radicais de cada termo. ANGULAR_COUPLING.json registra 54 controles de reacoplamento, 36 produtos de Gaunt, três integrais de Gaunt por quadratura exata em Arb e 15 recorrências de derivação. A auditoria artificial de \(y=1/2\) também fornece \(R_{0,2}=-3/16\), enquanto o elemento angular para multiplicação por \(P_1\) se anula pela regra triangular. A simetrização preserva a paridade e as translações continuam acoplando graus fora da banda de \(P_1\). Para todo \(m\) par, \(R_{0m}(y)=\int_{-1}^{1-y}P_m(t)\,dt\) tem derivada \(-P_m(1-y)\). Como esta derivada não é o polinômio nulo, nenhuma largura de banda fixa vale uniformemente para a família de translações.
