# Concentração do complemento por Bessel esférica

O operador de concentração considera a extensão por zero de funções em $[-a,a]$, a transformada de Fourier unitária e a restrição à união de $[l,r]$ e $[-r,-l]$. Para a paridade $p$ e exclusão dos primeiros $N$ modos, escreva $n_0=2N+p$. A normalização de Legendre dá

$$
g_{p,[l,r]}=rac{2a}{pi}int_l^r
  sum_{mge0}(2n_0+4m+1),j_{n_0+2m}(at)^2,dt.
$$

Esse traço majora a norma ao quadrado do operador restrito ao complemento. O cálculo dirigido também usa o limite 1, dado por Parseval.

## Cota da cauda evanescente

Seja $X$ um diádico com $arle X<n_0$. Para cada $0<xle X$, $j_n(x)>0$ quando $nge n_0$. Com efeito, $w=xj_n(x)$ é positivo e crescente perto de zero, e enquanto positivo satisfaz $w''=(n(n+1)/x^2-1)w>0$ nessa faixa. Um primeiro zero contradiz que $w'$ permaneça positivo.

A recorrência dá

$$
rac{j_{k}(x)}{j_{k-1}(x)}
=rac{1}{(2k+1)/x-j_{k+1}(x)/j_k(x)}.
$$

Para $kge n_0+1$, tome $A=(2n_0+3)/X>2$ e $q=2/(A+sqrt{A^2-4})$. Como $q(A-q)=1$, o mapa acima envia $[0,q]$ a $[0,q]$. As razões em graus suficientemente altos pertencem a esse intervalo, pela assíntota $j_k(x)sim x^k/(2k+1)!!$ para $x$ fixo. A indução decrescente prova que todas as razões de grau inicial $nge n_0$ são no máximo $q$.

Da identidade $j'_n=(n/x)j_n-j_{n+1}$ segue $j'_n/j_nge n_0/X-q=sigma>0$. Assim

$$
j_{n_0+2m}(at)le j_{n_0}(X)q^{2m}e^{-sigma a(r-t)}.
$$

A série geométrica com pesos lineares e a integração exata da envoltória dão

$$
g_{p,[l,r]}le
rac{j_{n_0}(X)^2,(1-e^{-2sigma a(r-l)})}{pisigma}
left(rac{2n_0+1}{1-q^4}+rac{4q^4}{(1-q^4)^2}ight).
$$

O programa arredonda $X$ e $q$ para cima e $sigma$ para baixo. O valor de $j_{n_0}(X)$ recebe um recinto Arb pela recorrência de energia e frações continuadas da V.40. Os testes comparam a cota com um traço parcial calculado por integração Acb e valores diretos de $J_{n+1/2}$.

## Comparação com a V.81

Com a largura arquivada da V.81 e corte $N=3450$, os recintos a 256 bits dão os seguintes valores na banda final. Os valores na tabela são majorantes arredondados para cima.

| Quantidade em $[4250,4500]$ | V.81 | Bessel par | Bessel ímpar |
| --- | ---: | ---: | ---: |
| Concentração | $8{,}790111	imes10^{-44}$ | $5{,}216854	imes10^{-50}$ | $2{,}921431	imes10^{-50}$ |
| Multiplicador de Schur, mantendo $|s|<20$ e os pesos da V.81 | $1{,}574992	imes10^{-40}$ | $9{,}347434	imes10^{-47}$ | $5{,}234549	imes10^{-47}$ |

As concentrações também melhoram nas seis bandas restantes. Em toda a faixa baixa, a cota em ambas as paridades é menor que $5{,}216854	imes10^{-50}$. O limite de cauda de Schur, recalculado com o mesmo débito da borda e dos polos, melhora por mais que $1{,}7580	imes10^{-42}$. O principal efeito no orçamento está nos multiplicadores cruzados.

A checagem adicional em $N=3438$ dá uma cota par na banda final menor que $4{,}23056	imes10^{-44}$, abaixo da cota da V.81 em $N=3450$. O cálculo em $N=3437$ dá uma cota par maior que a anterior. Essa comparação usa somente a faixa final. A mudança de dimensão ainda exige a montagem e a certificação da cabeça correspondente.

```sh
python -O -m NUMERIA_P93V85.bessel_tail --verify NUMERIA_P93V85/bessel_tail.json
python -m unittest NUMERIA_P93V85.test_bessel_tail
```

[Certificado dirigido](bessel_tail.json) · [Orçamento analítico da V.81](../NUMERIA_P93V81/analytic.json)
