# Reforço dos três pisos da cauda física

Mantemos os cortes \(N=1050\), \(N+512\) e \(N+1024\) por
paridade. O primeiro vem da forma física da S37. Se \(Q_i\) são
os três projetores de cauda consecutivos e \(K\) é a isometria
de Fourier com uma paridade fixa, a prova S37 oferece
\[
T\succeq dI+K_Q^*(L(t)-L(1338))_+K_Q,\qquad
L(t)=\log(t/(2\pi))-2/t^2-1/(3t).
\]
De fato, a estimativa espacial já inclui as treze translações e o
resto da região abaixo de 1338 é controlado pelo traço
evanescente. Acima de 1338 a monotonicidade de \(L\) e a
desigualdade de Binet permitem manter o incremento \(L(t)-L(1338)\).
Isso usa a mesma largura, polo e medida espectral da S37.

Escolhemos \(s_1=1950\), \(s_2=2600\) e \(\theta=2^{-16}\).
Sejam \(v_1\le L(s_1)-L(1338)\) e \(v\le L(s_2)-L(1338)\)
extremos inferiores Arb com \(0<v_1<v\).
O incremento domina \(v_1\mathbf 1_{[s_1,\infty)}+
(v-v_1)\mathbf 1_{[s_2,\infty)}\).
Para cada banda, escreva \(f=f_a+f_b\) com a separação
\(Q_1\mid(Q_2+Q_3)\) ou \((Q_1+Q_2)\mid Q_3\).
A isometria, Young e a cota de concentração
\(\|\mathbf 1_{[0,s_i)}Kf_b\|^2\le g_i\|f_b\|^2\) dão
\[
\|\mathbf 1_{[s_i,\infty)}Kf\|^2
\ge-\theta\|f_a\|^2+[1-(1+1/\theta)g_i]\|f_b\|^2.
\]
Somando os dois degraus com pesos positivos, com
\(q=1+1/\theta\), obtemos
\[
\begin{aligned}
d_a &=d-\theta v,\\
d_m &=d+(1-qg_1)v_1-\theta(v-v_1),\\
d_b &=d+(1-qg_1)v_1+(1-qg_2)(v-v_1).
\end{aligned}
\]
Os três resultados são arredondados para baixo em Arb. A cota de
\(d_b\) emprega cada concentração na sua banda e permite
\(g_1>g_2\). Os testes verificam melhora estrita e simultânea
dos três pisos em ambas as paridades. Na largura histórica e
com os extremos da S37, os limites inferiores decimais obtidos
em 384 bits são \(0{,}65751,1{,}0342,1{,}3219\) no par e
\(0{,}65798,1{,}0347,1{,}3224\) no ímpar.

A posição das linhas capturadas permanece a mesma. Assim podem
ser reutilizados os mesmos três Grams físicos positivos \(G_i\).
Majorando a inversa de \(T\), os coeficientes \(1/d_i\) diminuem
todos em ordem de Löwner. Se a cota do erro de acoplamento for
mantida, mas seu denominador for \(d_a\), o respectivo débito
também diminui. O teste de positividade de cada cabeça usa a
montagem e os recintos desse tamanho. Os pisos da cauda servem
como entrada para esse teste.
