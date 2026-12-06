# Débito excepcional da cabeça reduzida

Usamos as doze direções da V88 após remover os primeiros 600 modos de Legendre. Os recintos da Gram autenticada determinam a transformação de Cholesky. A reconstrução direta dos produtos dessas direções a partir dos 120 nós racionais também intersecta os recintos arquivados. As matrizes publicadas são recintos diádicos na mesma base ortonormal em cada paridade. [Certificado](exceptional.json)

Seja $P$ a projeção sobre os 600 modos mais as doze direções, e $Q=I-P$. O débito excepcional da cabeça é $D_X+(1/\eta)R_X$ na compressão às direções extras, onde $D_X$ designa a restrição e $R_X$ contém os produtos $\langle QD_Xu_i,QD_Xu_j\rangle$. Integramos as matrizes direta e cruzada sobre os três blocos refinados. Os pesos racionais integram exatamente o interpolante de grau 39 contra a densidade em degraus.

Para cada intervalo de comprimento $\ell$ e massa $M$, a cota do resto da média vetorial de $\mathcal F u(t)k_t$ é

$$
\frac{2a}{\pi_-}\,M\|u\|\,\frac{(2a\ell)^{40}}{40!}.
$$

A mesma expressão multiplicada por $\|v\|$ controla o produto escalar $\mathcal F u(t)\mathcal F v(t)$. A regra de Leibniz usa $\|\partial_t^n k_t\|\le\sqrt{2a/\pi}\,a^n$. O resto do interpolante segue por dualidade para o caso vetorial. O erro das fontes interpoladas da V88 e o erro intervalar da mudança de base são propagados em separado. Para formar $R_X$, projetamos primeiro os vetores atuados para fora dos 600 modos e retiramos depois os produtos da projeção sobre as doze direções ortonormais. [Implementação](exceptional.py)

| Densidade excepcional | Teto par de $D_X+16R_X$ | Teto ímpar de $D_X+16R_X$ |
| --- | ---: | ---: |
| V88 | 1,968813972 | 1,968705788 |
| Bloco 68 refinado a $1/4096$ | 1,966833089 | 1,966724933 |

Em todos os casos, $\|R_X\|\le2\times10^{-9}$ por Cholesky dirigido. A malha mais fina no bloco 68 diminui a massa de 4,1603604013671875 para 4,155904569580078125. O novo majorante é o mínimo ponto a ponto de dois majorantes certificados. A projeção física permanece a da V88, portanto a cota exterior anterior também se aplica por ordem de Loewner. Recalculamos a matriz cruzada, pois o termo quadrático do débito não resulta dessa ordem sozinho. [Certificado](exceptional.json)

A alternativa $\eta=72275/1048576$ mantém $c<1{,}96$, com piso exterior positivo. Em comparação com $\eta=1/16$, mudar apenas o termo $R_X/\eta$ reduz o débito excepcional em norma em menos de $3\times10^{-9}$. A alternativa exige a cobrança externa correspondente. Os testes da cabeça podem usar $\eta=1/16$ e os recintos de uma das duas densidades. O resultado desta análise tem alcance no débito excepcional. [Orçamento](exceptional.json)

Para o bloco misto direto $B_X=P_{600}D_XU_{600}$, a mesma ação interpolada fornece a Gram $B_X^*B_X$ das 600 linhas. As cotas de norma quadrática com a densidade V88 são $0{,}038243786$ no setor par e $0{,}038019071$ no ímpar. O artefato também inclui os recintos com sinal dos primeiros quatro modos de cada paridade. [Matrizes mistas](exceptional.json)

```bash
OPENBLAS_NUM_THREADS=1 python -O -m NUMERIA_P93V89.exceptional /caminho/V88-evidence.zip \
  --verify NUMERIA_P93V89/exceptional.json
python -m unittest -v NUMERIA_P93V89.test_exceptional
```
