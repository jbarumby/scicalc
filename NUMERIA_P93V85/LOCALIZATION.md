# Localização assinada e pesos de Young

A largura racional, as 21.624 células do déficit, os 2.862 blocos e o corte de 600 modos por paridade vêm da V.81 autenticada. A V.85 revalida os pivôs LDL das médias de célula em Arb a 192 bits e refaz os limites de Hilbert–Schmidt entre blocos. Os tetos abaixo são racionais arredondados para cima. [Certificado](localization.json) · [Proveniência da V.81](../NUMERIA_P93V81/README.md)

| Esquema | Teto comum para $c$ | Fatores de Young |
| --- | ---: | --- |
| Montagem V.81 | 1,775000 | Arquivados |
| Traço da covariância | 1,774206 | Arquivados |
| Traço e ajuste de Schur | 1,770735 | Arquivados |
| Melhoria conjunta | 1,772573 | Bloco 60 de 32 para 31, bloco 495 de 14 para 12 |

## Traço da covariância e comparação em ordem de Loewner

Seja $E_i$ a avaliação de Fourier na união de células do bloco $i$ com a medida base $d(t)dt$. Seja $P_i$ a projeção ortogonal sobre as funções constantes em cada célula do bloco. A contribuição do resíduo $(I-P_i)E_i$ é positiva. Sua norma quadrática é limitada pelo traço

$$
\sum_{I_j\subset i} m_j\left(\frac1h\int_{I_j} K_\sigma(t,t)\,dt-\overline K_{\sigma,jj}\right),
\qquad h=1/16,\quad m_j=h d_j.
$$

A identidade é a diferença de dois traços de operadores positivos de classe traço, pela ortogonalidade da projeção. A média de $K_\sigma(t,t)=a/\pi+\sigma\,\sin(2at)/(2\pi t)$ usa a integral seno. Para as médias duplas permanece o segundo primitivo de V.81. A menor cota dirigida do traço e de Poincaré é somada à cota LDL das médias. Os pesos positivos de Schur da V.81 bastam para a primeira melhoria. Multiplicar o peso do bloco 60 por $49/50$ e arredondar para baixo em cada paridade melhora a maior soma de linha. As cotas são verificadas pelas somas racionais completas.

Para a alternativa conjunta, o verificador tenta diminuir os coeficientes $k_i$ de Young enquanto ambas as paridades satisfazem a reserva de linha de Schur. Reduzir $k_i$ diminui o débito $k_iP_{600}E_i^*E_iP_{600}$. O aumento da razão complementar $k_i/(k_i-1)$ é contabilizado em todas as linhas afetadas. A alternativa conjunta reduz a massa do débito de $20594042069/8000000$ para $41012407583/16000000$. Os dois esquemas melhorados têm $c<71/40$ e aumentam o piso da cauda. Os coeficientes de cada Gram espectral, do polo e da borda na correção de Schur foram comparados exatamente. Com a largura e o corte fixos, essas desigualdades dão dominância em ordem de Loewner sobre a cabeça suficiente da V.81. O certificado verifica a comparação analítica.

## Testemunho no complemento dos primeiros 600 modos

No bloco 60, use o vetor de coeficientes $\sqrt{m_j}$ na base ortonormal das constantes de célula. O núcleo comprimido é $E_iQ_{600}E_i^*$, com $Q_{600}=I-P_{600}$. Do numerador base $\sum_{j,l}m_jm_l\overline K_{\sigma,jl}$, subtraia exatamente a soma dirigida dos quadrados dos 600 coeficientes Fourier–Legendre médios dessa paridade.

As médias dos coeficientes usam Gauss–Legendre de ordem 3 em cada uma das 18 células. A sexta derivada real é limitada por $a^6\sqrt{2a/\pi}$ por Cauchy–Schwarz na integral de Fourier. A regra e a média têm massa unitária e coincidem até grau 5, daí o erro por média estar limitado por $2\sqrt{2a/\pi}(ah/2)^6/6!$. A recorrência de Bessel e a aritmética Arb dão os recintos restantes. A fase constante $i^n$ de cada modo cancela no seu quadrado.

Com o fator V.81 de 32, o quociente comprimido é maior que 1,742970 na paridade par e 1,743147 na ímpar. Isso exclui uma cota $c\le1{,}74$ para o multiplicador positivo complementar desses dados. Como a alternativa conjunta diminui $k_i$ ponto a ponto, o multiplicador complementar aumenta e a mesma obstrução se aplica. O testemunho tem alcance na tabela e na decomposição de Young fixadas.

```bash
export OPENBLAS_NUM_THREADS=1
python -O -m NUMERIA_P93V85.localization --verify NUMERIA_P93V85/localization.json
python -m unittest -v NUMERIA_P93V85.test_localization
```
