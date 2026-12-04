# Pré-análise da janela acima de log(23)/2

A V85 escolhe a meia-largura racional $a$ registrada em [prime23.json](prime23.json), com $2a-\log(23)$ próximo de $5\times10^{-77}$. Os intervalos para os logaritmos demonstram $\log(23)<2a<\log(25)$. O símbolo regular conserva 12 termos de potências primas até 19, e a nova translação usa o peso $\log(23)/\sqrt{23}$. O parâmetro de piso baixo continua $\beta=2$.

## Cotas escalares reproduzidas

| Quantidade | Cota dirigida |
| --- | --- |
| Margem de Binet do símbolo regular deslocado a partir de $21\,000\,000$ | $>1/200$ |
| Margem após a reserva da borda para $\Omega=150\,000\,000$ | $>9/100$ |
| Margem do mesmo argumento no corte antigo $\Omega=50\,000\,000$ | $<-1$ |
| Débito de borda $\gamma$ | $<2{,}005\times10^{-76}$ |
| Débito de borda $\varepsilon$ | $<5{,}984\times10^{-206}$ |
| Resto GL120 em norma, com 3675 modos por paridade | $<2{,}816\times10^{-96}$ |
| Concentração baixa do complemento no mesmo corte | $<6{,}326\times10^{-48}$ |
| Piso da cauda sob hipótese de localização $c\le 1{,}95$ | $>0{,}049$ |
| Débito de Schur nas mesmas condições | $<5{,}624\times10^{-44}$ |

Para $t>0$, a segunda fórmula de Binet em $z=1/4+it/2$ dá

$$
\Re\psi(z)-\log\pi\ \ge\ \log(t/(2\pi))-2/t^2-1/(3t).
$$

A parte real do logaritmo é $\log|z|$, o termo racional custa no máximo $1/(2t^2)$, e o denominador do resto de Binet satisfaz $|z^2+u^2|\ge|\Im z^2|=t/4$. A integral do peso $u/(e^{2\pi u}-1)$ é $1/24$. O lado direito é crescente. Subtrair a massa das 12 amplitudes e $\beta=2$ dá a verificação acima do fim proposto da tabela. Para a borda, subtrai-se adicionalmente $\kappa(1+1/\eta)$, com $\kappa=\log(23)/\sqrt{23}$ e $\eta=8/15$. Os dois sinais positivos também foram reavaliados com série racional para os logaritmos, raiz inteira dirigida e a cota $\pi<22/7$.

Separar as frequências em $\Omega$ permite reutilizar a desigualdade de bordo V81. Para $\delta=2a-\log(23)$, seus débitos são $\gamma=4\kappa(1+\eta)\delta$ e $\varepsilon=\gamma\delta^2\Omega^3/(9\pi)$. A avaliação na borda usa $e(x)=\sin(\Omega(a-x))/(\pi(a-x))$, com $\|e\|^2\le\Omega/\pi<48\,000\,000$.

## Quadratura e complemento

Em frequência complexa, escreva a parte arquimediana como a média de $\psi(1/4+iz/2)$ e $\psi(1/4-iz/2)$. As 64 elipses $E_4$ dos painéis de comprimento $1/4$ conservam $\Re w\ge17/128$ para cada argumento. Nos 281 demais painéis, a recorrência por oito unidades dá $\Re(w+8)\ge3/4$, e cada denominador da recorrência tem módulo pelo menos $7/2$. Com Binet e $|\cos(x+iy)|\le\cosh y$, Arb confirma as envoltórias de integrando $100$ e $10^{41}$. A transformação de cada função de Legendre normalizada obedece $|\widehat\phi_n(z)|\le\sqrt{2a}\,e^{a|\Im z|}$, e a integração sobre frequências positivas usa $dt/\pi$. O erro GL120 por painel $J$ é no máximo $16|J|M_J/(3\cdot4^{240})$, obtido da cauda de Chebyshev e da massa dos pesos. Os recintos dos valores nos nós pertencem à futura montagem.

Para o complemento $Q_N$ dos primeiros $N=3675$ modos de cada paridade, o truncamento de Chebyshev do núcleo de Fourier em grau $2N-1$ dá, numa banda $[l,r]$, a cota de concentração

$$
 g_{[l,r]}\le \frac{8a_+e^{a_+r(\rho-\rho^{-1})}\rho^{-4N}}{\pi(1-\rho^{-1})^2}
 \min\{r-l, [a_-(\rho-\rho^{-1})]^{-1}\},
\qquad a_-=1{,}567,\ a_+=1{,}568.
$$

O orçamento supõe uma localização dirigida que concentre o débito explícito nos primeiros 600 modos e deixe carga $c\le1{,}95$ no complemento. Nesse caso, o piso exterior começa em $2-c$ e paga o símbolo de baixa frequência, o polo, a borda e o erro escalar. A parte regular satisfaz $|s(t)|<21$ em $[0,4500]$. Para o polo $v=P_\sigma e^{x/2}$, Taylor dá $\|v\|^2<5$ e $\|Q_Nv\|^2<16/((2N)!)^2$. Os termos cruzados usam as sete bandas, polo e borda com pesos positivos de Cauchy–Schwarz de soma um. Para cada banda, o coeficiente à frente da Gram é $21^2g_i/(w_i\mu)$, com piso exterior $\mu$. As Grams das bandas disjuntas somam no máximo a identidade. O orçamento prova $\|D^{-1}C^*\|<1{,}061\times10^{-21}$, condicionado à localização, e continua exigindo um piso positivo para a cabeça completa após o débito de Schur.

## Obstrução dirigida à localização anterior

Em $[5266{,}125,5267{,}25]$, 288 células de comprimento $1/256$ fornecem uma função degrau racional $d_-(t)\le[-s(t)]_+$, com massa $4{,}13053280078125$. Cada valor decorre da monotonicidade da parte real da digama e de uma cota de Taylor para a soma de cossenos. No operador de Gram de frequência ponderado por $d_-$, teste a função $\sqrt{d_-}$. Seu quociente é a massa vezes uma média do núcleo sinc refletido da paridade. Para a parcela de diferença, $\sin y/y\ge1-y^2/6$ reduz a perda à variância exata da distribuição $d_-(t)dt/\int d_-$. Para a parcela refletida, $|\sin(a(t+u))/(\pi(t+u))|\le1/(2\pi l)$, com $l=5266{,}125$. Isso certifica cota inferior $1{,}9705$ para a norma do déficit em cada paridade antes da projeção.

Para remover os primeiros 600 modos, escreva $u(x)=xj_n(x)$ e $b(x)=1-n(n+1)/x^2$. A equação $u''+bu=0$ implica $(u'^2+bu^2)'=b'u^2\ge0$ onde $b>0$. A energia tende a 1 pela assintótica usual dos Bessel esféricos. Logo $j_n(x)^2\le1/(x^2-n(n+1))$. Aplicada à soma das projeções Fourier para $n\le1199$, a cota custa menos de $0{,}044524$ no quociente. O déficit comprimido tem norma maior que $1{,}92598$ nas duas paridades. Portanto, o teto V81 de $71/40=1{,}775$ falha nessa janela, mesmo após remover 600 modos. A direção testemunha pertence ao operador de déficit positivo. O cálculo deixa em aberto o sinal da forma de Weil e a hipótese $c\le1{,}95$.

## Reprodução

    python -m NUMERIA_P93V85.prime23 --verify NUMERIA_P93V85/prime23.json
    python -O -m NUMERIA_P93V85.prime23 --verify NUMERIA_P93V85/prime23.json
    python -m unittest NUMERIA_P93V85.test_prime23
    python -m NUMERIA_P93V85.prime23 --scout 21000000

A busca usa float64 exclusivamente para contagem exploratória. Na faixa inteira, sinalizou 37.043 de 335.928.000 células, em 5.213 componentes. O trecho inicial até 64500 contém 16.571 propostas em 1.911 componentes. A próxima etapa é construir e verificar a tabela completa, incluindo os intervalos omitidos, e calcular a localização assinada ou refazer a separação entre os modos baixos e seu complemento. A positividade exige em seguida os dois setores no corte completo.
