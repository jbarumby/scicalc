# Refinamento dos blocos excepcionais e separação por momentos

A tabela oficial da V86 continua a fornecer o majorante fora dos três blocos 68, 175 e 424. Dentro deles, o verificador divide cada célula original em 64 partes e calcula um novo majorante de $[-s_{12}(t)]_+$ em malha $1/1024$. Usa monotonicidade da parte real de $\psi(1/4+it/2)$ para o extremo inferior do termo arquimediano e Taylor de ordem um com majorante de curvatura para a soma dos doze cossenos. Cada teto é arredondado para cima ao milionésimo. O mínimo com a densidade oficial continua majorando o déficit, e o novo operador positivo é menor em ordem de Loewner. [Recintos refinados](refine.json)

| Bloco | Massa oficial | Massa refinada, cota superior | Norma refinada, cota superior nas duas paridades |
| --- | ---: | ---: | ---: |
| 68 | 4,5750091875 | 4,160361 | 1,988666 |
| 175 | 4,37532175 | 3,956922 | 1,894211 |
| 424 | 4,2411345625 | 3,822094 | 1,834662 |

No suporte de cada bloco, $a|t-u|<\pi$. O sinc da diferença é positivo e decrescente na distância, de modo que a menor distância entre cada par de subcélulas produz uma cota. A reflexão entra com módulo limitado por $1/[\pi(t+u)]$. Escalas positivas sugeridas numericamente são verificadas por somas de Schur inteiras com intervalos arredondados para cima. Para dois blocos distintos, o módulo do núcleo é limitado usando a separação dos suportes e $|\sin|\le1$. As massas dão a cota Hilbert–Schmidt correspondente. Um teste de Schur entre os três blocos dá $\|D_X\|<1{,}989975$.

## Orçamento com até doze direções

Em cada bloco excepcional $J$, o espaço de localização contém os vetores de Riesz associados aos polinômios $(t-m_J)^j$, $0\le j<r$, na medida refinada do bloco, sendo $m_J$ o ponto médio. O mesmo espaço contém os primeiros 600 modos de Legendre. Denote sua projeção por $P$ e ponha $Q=I-P$.

Para $f\in Q$, sua transformada normalizada fica ortogonal aos polinômios em cada espaço de frequência ponderado. Sua norma no bloco é então limitada pelo erro da série de Taylor em $m_J$ até grau $r-1$. Cauchy–Schwarz na integral de Fourier dá

$$
\left|\frac{d^r}{dt^r}\frac{\widehat f(t)}{\sqrt\pi}\right|^2
\le\frac{2a^{2r+1}}{(2r+1)\pi}\|f\|^2.
$$

Somar as integrais exatas das funções degrau refinadas dá

$$
\|QD_X Q\|\le\rho_r
=\frac{2a_+^{2r+1}}{(2r+1)\pi_-(r!)^2}
\sum_J \int_J d_+(t)(t-m_J)^{2r}\,dt.
$$

Com $\eta=1/16$, Cauchy–Schwarz no termo cruzado permite pagar o débito excepcional na cabeça por $P D_XP+\eta^{-1}P D_X QD_XP$. Na cauda paga-se $\rho_r+\eta$. Pela positividade de $D_X$, o débito da cabeça é majorado por $(1+\rho_r/\eta)P D_XP$. Para os blocos ordinários, a cota certificada no espaço inteiro continua válida após compressão. Somando as duas formas positivas, a cota global, em cada paridade, é $c_{Y,\sigma}+\rho_r+\eta$.

Com até nove direções, a cota global fecha, enquanto o limite superior do débito excepcional da cabeça excede 2. **Com até doze direções**, o recálculo certifica $\rho_4<1{,}316\times10^{-5}$, $c<1{,}953573$ e débito excepcional finito com norma inferior a $1{,}990393$. Esse último limite é para a parcela excepcional. A cabeça completa também contém o débito ordinário, o símbolo de baixa frequência, o polo, a borda e o Schur externo. [Orçamento exato](moment_budget.json)

## Independência e trabalho restante

As doze fontes de frequência têm suportes separados por bloco. Em cada bloco, a densidade refinada é positiva em um subintervalo. Assim, os quatro polinômios de grau até três são independentes nessa medida. As transformadas inversas pares ou ímpares dessas fontes se estendem a funções inteiras e convergem a zero no eixo real pelo lema de Riemann–Lebesgue. Se uma combinação delas coincide com um polinômio de Legendre em $[-a,a]$, a identidade analítica estende a igualdade ao eixo real. O decaimento obriga o polinômio a ser zero. A injetividade da transformada de Fourier e a separação dos suportes então obrigam todos os coeficientes a zero. Isso prova independência mesmo após remover qualquer número finito de modos de Legendre.

Uma projeção final que contenha os modos de Legendre e as doze direções só diminui a concentração exterior, e mantém o novo débito finito dentro da cabeça. O orçamento dirigido dá piso exterior maior que $0{,}04642709$ e norma de eliminação inferior a $1{,}143\times10^{-21}$. Para a quadratura regular, qualquer vetor unitário do novo espaço está suportado em $[-a,a]$ e sua transformada inteira satisfaz $|\widehat f(z)|\le\sqrt{2a}\,e^{a|\Im z|}$. Portanto as envoltórias verificadas da digama e dos cossenos também controlam o produto holomorfo de duas transformadas dessas funções. Para dimensão até 3.687, isso dá resto GL120 inferior a $2{,}825\times10^{-96}$ em norma. As avaliações nos nós e os integrais dos débitos de função degrau continuam sendo cálculos separados. Ainda faltam recintos quantitativos para a Gram das doze direções, para seus acoplamentos com o débito ordinário e para os novos elementos da cabeça, antes dos pilotos de 200 e 400.
