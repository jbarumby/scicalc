# Símbolo regular e acoplamentos das doze direções

O espaço testado usa as doze direções de momentos V88 após a projeção ortogonal sobre o complemento dos primeiros 600 modos de Legendre. As duas paridades usam as Grams autenticadas da V88. Se a Gram for $G=LL^*$, então a congruência por $L^{-1}$ transporta as matrizes das direções brutas para as direções ortonormais. Os intervalos de $G$ propagam-se pelo cálculo de Cholesky e por cada produto intervalar.

## Avaliação a partir de dois Bessel esféricos

Com $x=at$, $y=au$ e $J=1199$, subtraia as duas recorrências de três termos dos Bessel esféricos e some sobre $n\le J$. A soma telescopa. A identidade completa é a expansão de Parseval da exponencial no intervalo em polinômios de Legendre, com resultado $\sin(y-x)/(y-x)$. O núcleo da cauda fica

$$
R_J(x,y)=\sum_{n>J}(2n+1)j_n(x)j_n(y)
=\frac{xy}{y-x}\bigl[j_J(x)j_{J+1}(y)-j_{J+1}(x)j_J(y)\bigr].
$$

Na paridade $p$, o núcleo projetado e normalizado é $a[R_J(x,y)+(-1)^p R_J(x,-y)]/\pi$. Todas as frequências fontes são maiores que 5266 e a banda regular termina em 4500. Assim, os denominadores $y-x$ e $y+x$ ficam afastados de zero. A fórmula usa dois Bessel no extremo da recorrência a cada nó e evita a diferença de duas grandes somas de núcleos.

Cada átomo $t_i$ usa os pesos racionais V88, inclusive os sinais dos momentos ímpares. Para cada grupo, escreve-se $t_i=m+v_i$. Os recíprocos $1/(m\pm u+v_i)$ são somados por 12 termos geométricos em $v_i/(m\pm u)$, com resto dirigido

$$
 \frac{q^{12}}{D(1-q)}\sum_i |b_i t_i j_n(at_i)|,
 \qquad D=m-4500,\quad q=\max |v_i|/D .
$$

A interpolação das fontes recebe o erro em norma de Hilbert já demonstrado na V88. A norma da avaliação Fourier normalizada é no máximo $\sqrt{2a/\pi}$. Para argumentos abaixo de 780, a representação integral de Rodrigues limita $|j_n(x)|\le x^n/(2n+1)!!$. Nos demais, a recorrência certificada da V40 avalia o ponto médio Arb, com correção de raio usando $|j'_n|\le1/2$.

## Quadratura, polos, borda e Schur

A matriz assinada é $\int_0^{4500}s_{12}(u)F(u)F(u)^*\,du$, com $F$ a avaliação normalizada das doze direções. Os 345 painéis V85 conservam seus envelopes de Bernstein. GL48 é exata até grau 95. Portanto, os envelopes comprovados na V85 e o fator $16/(3\cdot4^{96})$ produzem erro em norma inferior a $4{,}572\times10^{-12}$, mesmo após transportar para a base ortonormal. Os erros da aritmética nos nós estão nos próprios intervalos da matriz. As cotas de norma por soma de linhas são inferiores a $0{,}016803$ no setor par e $0{,}013023$ no ímpar. O certificado conserva a matriz assinada inteira. [Matrizes e recintos](low_couplings.json)

O polo é $2(-1)^p vv^*$. Sua norma após projeção vale menos que $32/(1200!)^2$ pela série de Taylor de $e^{x/2}$ e pela ortogonalidade aos primeiros 600 modos. A borda é o débito de posto um $\gamma ee^*$ nos coeficientes transportados para a base ortonormal. As ações de borda usam as integrais seno e cosseno, com a parte Legendre removida em aritmética intervalar. Os débitos de norma ficam abaixo de $1{,}03\times10^{-75}$ e $1{,}23\times10^{-75}$ nos setores par e ímpar. O arquivo também fornece $\varepsilon$ e o teto de Schur da V87 para a futura cabeça ampliada que contenha essas direções. Esse teto usa a reserva exterior certificada para a localização refinada.

## Cota matricial para os termos cruzados do símbolo baixo

Se $E$ é a transformação de Fourier normalizada restrita à banda baixa, então $E^*E\preceq I$. Para qualquer projeção ortogonal $P$ do lado de chegada, o acoplamento $C=PE^*s_{12}E|_S$ satisfaz

$$
C^*C\preceq (E|_S)^*s_{12}^2(E|_S).
$$

A cota se aplica ao bloco para os primeiros 600 modos, aos demais modos e ao exterior. Ela mantém uma matriz de Loewner $12\times12$, que pode ser usada no lugar do teto escalar quando se conhece uma direção. A integração dirigida de $s_{12}^2$ usa as mesmas elipses. Binet e a recorrência dão cota 27 para a parte arquimediana e constante. Somar os cossenos em valor absoluto dá envoltórias 100 e $10^{21}$ para um fator adicional $s_{12}$, nas duas famílias de painéis. GL64 fornece a nova matriz com erro em norma abaixo de $2{,}479\times10^{-10}$. As cotas escalares correspondentes para $\|C\|$ são $0{,}318854$ e $0{,}282901$. A cota é específica aos acoplamentos do símbolo regular. [Gram cruzada](low_mixed.json)

## Reprodução

    python -m NUMERIA_P93V89.low_couplings --verify NUMERIA_P93V89/low_couplings.json
    python -m NUMERIA_P93V89.low_couplings --mixed-verify NUMERIA_P93V89/low_mixed.json
    python -m unittest NUMERIA_P93V89.test_low_couplings
