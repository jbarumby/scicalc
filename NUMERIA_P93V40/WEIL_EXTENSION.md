# Extensão do método de Weil

## Cauda da forma exata na janela de 16

Seja $Q_N$ a projeção que retira os primeiros $N$ modos de Legendre de cada paridade. Na meia-largura racional $a$ desta etapa, o operador dos primos tem os deslocamentos $\pm\log q$ para $q=2,3,4,5,7,8,9,11,13,16$. Cada translação é truncada ao intervalo $[-a,a]$ e tem peso $\Lambda(q)/\sqrt q$. Para $w(x)=1+x^2/(2a^2)$, o teste de Schur ponderado reduz o limite de linha a

$$
\sum_{q,\,\sigma:\,|x+\sigma\log q|\le a}
\frac{\Lambda(q)}{\sqrt q}\,w(x+\sigma\log q)\le 4{,}4\,w(x).
$$

Há 21 intervalos entre mudanças da lista de deslocamentos ativos. Em cada um, a diferença é um polinômio quadrático. Arb verifica os extremos e, quando necessário, o vértice. A simetria dos deslocamentos dá a cota de operador $4{,}4$. Para a parte arquimediana, a cota inferior de Binet acima de $t_0$ é $\alpha=\log(t_0/(2\pi))-2/t_0^2-1/(3t_0)$. A monotonicidade da parte real da digama fornece a cota global $b=\psi(1/4)-\log\pi$. Com $g$ limitando a concentração de $Q_N$ abaixo de $t_0$, o piso é $\alpha-(\alpha-b)g-4{,}4$, com a perda fatorial do polo acrescentada no setor ímpar.

| Modos retirados por paridade | Corte $t_0$ | Piso inferior válido nas duas paridades |
| ---: | ---: | ---: |
| 370 | 514 | $0{,}0016371$ |
| 600 | 820 | $0{,}47101779$ |

São cotas para a **compressão da forma exata** na cauda, incluindo o deslocamento de 16. O acoplamento com a parte de baixa ordem precisa de uma verificação própria. As cotas do complemento do minorante localizado no corte de 3.309 têm outra forma de operador. [Cauda após 370](actual_tail_370.json) · [Cauda após 600](actual_tail_600.json)

## Acoplamento arquimediano em coordenadas físicas

Escreva $K(s)=e^{-s/2}/(1-e^{-2s})$ para $s>0$ e $K_0(s)=K(s)-1/(2s)$. Para o modo ortonormal $\phi_n$ em $[-a,a]$, com extensão por zero, a contribuição arquimediana é

$$
\mathcal{A}\phi_n(x)=
(H_n-\gamma_E-\log(2\pi))\phi_n(x)
-\tfrac12\log(a^2-x^2)\phi_n(x)
-\int_{-a}^a K_0(|x-y|)\phi_n(y)\,dy .
$$

A série integral da digama em coordenadas físicas tem a diferença $[\phi_n(x)-\phi_n(y)]K(|x-y|)$ e as perdas de suporte $J(a-x)+J(a+x)$, onde $J(d)=\int_d^\infty K(s)ds$. A substituição $z=e^{-s/2}$ dá

$$
J(d)=\tfrac12\log\frac{1+e^{-d/2}}{1-e^{-d/2}}+\arctan(e^{-d/2}),\qquad
J(d)+\int_0^d K_0(s)ds=\log 2+\pi/4-\tfrac12\log d.
$$

Para o termo singular, $p\mapsto\int_{-a}^a [p(x)-p(y)]/|x-y|\,dy$ é simétrico e conserva o grau. Seu coeficiente de ordem $n$ sobre $x^n$ é $2H_n$, obtido separando em $y<x$ e $y>x$ e usando a soma finita de potências. Por ortogonalidade, atua como $2H_n$ em $\phi_n$. Usar $\psi(1/4)=-\gamma_E-\pi/2-3\log2$ dá a constante acima. A singularidade logarítmica nos extremos é quadrado-integrável. Os testes verificam a identidade singular por recorrências polinomiais exatas e a primitiva $J$ por quadratura Acb.

O acoplamento do termo logarítmico tem fórmula fechada. Para $m>n$ da mesma paridade,

$$
\left\langle\phi_m,-\tfrac12\log(a^2-x^2)\phi_n\right\rangle
=\frac{\sqrt{(2m+1)(2n+1)}}{m(m+1)-n(n+1)} .
$$

No intervalo normalizado, comute o operador de Legendre com $\log(1-x^2)$. O fator $(1-x^2)$ vezes a derivada do logaritmo é $-2x$. Para $m>n$, a ortogonalidade elimina $\int xP_n'P_m$. Integrar $\int xP_m'P_n$ por partes dá $1+(-1)^{m+n}$. Isso produz a fórmula e dá zero entre paridades distintas. A implementação foi conferida por integração exata de momentos de $\log u$ e $\log(1-u)$ em $[0,1]$. [Implementação](archimedean_cross.py) · [Teste racional](test_archimedean_cross.py)

O núcleo $K_0$ é analítico em $|s|<\pi$. Em $|s|=3{,}13$, escreva $K(s)=e^{s/2}/(2\sinh s)$. A identidade $|\sinh s|^2=\sinh^2(\Re s)+\sin^2(\Im s)$ dá $|\sinh s|>0{,}01$, separando em $|\Re s|\ge0{,}01$ e seu complementar. Isso dá $|K_0|<250$ e uma cota geométrica para o resto de Taylor até $2a<3{,}13$. Um termo de núcleo $|x-y|^k$ leva um polinômio de grau $n$ a grau no máximo $n+k+1$, por integração em ambos os lados de $x$. Assim, para $N>M$ e Taylor de grau $d=2(N-M)-2$, os termos polinomiais têm projeção $Q_N$ nula ao agir em $P_M$. A norma da projeção do resto é limitada por

$$
2a\,250\,\frac{(2a/3{,}13)^{d+1}}{1-2a/3{,}13}.
$$

O replay usa uma elipse de Bernstein de parâmetro 4 sobre $[0,2a]$. Ela cabe no retângulo $|\Re z|\le5$, $|\Im z|\le8/3$. Fora de $|z|<1/4$, ou $|\Re z|\ge1/8$ ou $|\Im z|\ge\sqrt3/8$, de modo que $|\sinh z|>1/8$. Isso dá $|K_0|\le4e^{5/2}+2<60$. O princípio do máximo estende a cota ao disco removível. O erro de Chebyshev é no máximo $40\cdot4^{-d}$, e a norma da projeção do erro é no máximo $80a\cdot4^{-d}$.

Para a testemunha par normalizada de 103 modos do teste escalar anterior, a norma de acoplamento do logaritmo com $Q_{370}$ é menor que $1{,}157\cdot10^{-38}$. A cota para o núcleo regular é menor que $5{,}611\cdot10^{-319}$. Com $Q_{600}$ as cotas são $6{,}420\cdot10^{-39}$ e $6{,}331\cdot10^{-596}$. A cota logarítmica expande $(\lambda_m-\lambda_n)^{-1}$ em ordem geométrica e preserva os momentos com sinal da testemunha. A soma dos quadrados do fator restante é limitada por $\sum_{m\ge m_0}(2m+1)/[m^2(m+1)^2]=1/m_0^2$. [Recinto da testemunha](archimedean_witness_cross.json)

Para usar o piso $\mu$ da cauda exata, tome $C=Q_N W P_N$ para a forma de Weil $W$. É suficiente verificar $P_N W P_N-\mu^{-1}C^*C\succ0$. As fórmulas acima calculam parte de $C$ e controlam o núcleo regular fora das bandas. Falta verificar a combinação com os deslocamentos primos por partes e o polo, inclusive os termos mistos em $C^*C$.

## Auditoria para montagem inteira

Em um painel de Gauss–Legendre de ordem 120 no intervalo de frequência $[3904,3920]$, tomamos os modos 601 a 800 por paridade. Separamos os 113 nós de peso positivo e os 7 negativos da soma espectral. Quantizamos os fatores a 48 bits fracionários. Os produtos inteiros exatos do FLINT dão a Gram diádica. Se $Z$ é um fator e $\widehat Z$ a quantização, o erro do produto é limitado em norma por $2\|\widehat Z\|_F\|Z-\widehat Z\|_F+\|Z-\widehat Z\|_F^2$. Somar as duas cotas dirigidas deu menos de $2{,}482\cdot10^{-13}$ em ambas as paridades. Uma multiplicação Arb independente ficou dentro desse erro. Esta medição cobre um painel. A progressão de Schur continua a usar a montagem integral em Arb. [Auditoria do painel](spectral_gram_audit.json)

## Janelas maiores

O uso da soma absoluta $M(a)=2\sum_{q\le e^{2a}}\Lambda(q)/\sqrt q$ na reserva de Binet tem custo crescente. Denote por $\psi_{\mathrm{Ch}}(x)=\sum_{n\le x}\Lambda(n)$ a função de Chebyshev. Para $X=e^{2a}$ e $n=\lfloor X/2\rfloor$, cada valoração de $\binom{2n}{n}$ é limitada pela contagem das potências do primo até $2n$. Portanto $\psi_{\mathrm{Ch}}(X)\ge\log\binom{2n}{n}\ge2n\log2-\log(2n+1)$. Segue que $M(a)\ge 2\psi_{\mathrm{Ch}}(X)/\sqrt X$ cresce pelo menos como $e^a$. A certificação que exige $\log\Omega$ acima de $M(a)$ torna $\Omega$ pelo menos exponencial em $e^a$.

Uma compensação exata preserva o termo contínuo junto aos polos. Para $g(u)=\int f(x+u)\overline{f(x)}dx$, ponha $G(u)=g(u)+g(-u)$ e $R(x)=\psi_{\mathrm{Ch}}(x)-(x-1)$. A contribuição líquida dos polos e primos é

$$
\int_0^{2a}G(u)e^{-u/2}\,du
-\int_1^{e^{2a}} \frac{G(\log x)}{\sqrt x}\,dR(x).
$$

Isso segue de $dx/\sqrt{x}=e^{u/2}du$ e do termo dos polos $G(u)(e^{u/2}+e^{-u/2})$. O primeiro termo restante é não negativo, pois $e^{-|u|/2}$ tem transformada positiva. Controlar o segundo termo para suportes arbitrariamente largos continua um problema em aberto nesta abordagem.
