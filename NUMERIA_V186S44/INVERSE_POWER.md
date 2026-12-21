# Potências inversas na fronteira dos 1050 modos

Seja `a` a semilargura racional, `K` a isometria de Fourier da paridade e `I`
a primitiva de Volterra com base em `-a`. A cauda começa no grau
`n0 = 2N+p`. Os coeficientes assinados `c_j` são os de
`NUMERIA_V186S41.high_arch.expansion`. Eles aproximam a diferença entre
a digama e o logaritmo, e o resto continua sujeito à S41.

Para um modo de cauda de grau `n >= 2j`, a primitiva `I^(2j) P_n` e
suas derivadas de ordens inferiores a `2j` se anulam em `-a` pela
construção e em `a` pela ortogonalidade de Legendre contra polinômios de
grau inferior a `n`. A extensão por zero tem derivada distribucional
de ordem `2j` igual à extensão por zero de `P_n`. A transformada
fornece

```math
t^{-2j}KP_n=(-1)^j K I^{2j}P_n .
```

O lado direito pertence a L². A identidade se estende à cauda inteira
pelo fechamento do multiplicador e pela cota
`||I^k|| <= (2a)^k/k!` de Young para a convolução da primitiva.
No pareamento misto, o multiplicador age sobre o modo de cauda e a
isometria transfere o produto escalar para o intervalo físico. Nenhuma
hipótese de domínio sobre um modo baixo multiplicado por `t^(-2j)`
é necessária.

A coluna racional de `(-I²)^j P_n` vem da recorrência
`powered_column` da S43 com `confined=False`. Cada passo altera o
grau em -2, 0 ou 2. Executar os passos em largura 1 e multiplicar por
`a^(2j)` dá os mesmos coeficientes, pois cada passo leva um fator
`a²`. Se `u[m,n]` é a soma racional dos coeficientes ponderados por
`c_j`, a entrada ortonormal é

```math
u_{mn}\sqrt{(2n+1)/(2m+1)}.
```

Para o grau `n = 2(N+i)+p` da cauda e
`m = 2(N-1-l)+p` da cabeça, a condição necessária é
`i+l+1 <= j`. No corte completo e com ordem 20, há no máximo 210
entradas por paridade. Os prefixos até 1030 têm contribuição nula.
Em 1031 aparece a primeira entrada, da vigésima potência. O cálculo é
válido inclusive para o prefixo completo de 1050 modos por paridade
no sentido da contagem de modos da S43.

Para reutilizar a montagem da S43, some a entrada assinada às linhas
`arch_log_pair - translation_row` antes de formar o Gram no primeiro
bloco da cauda. As duas bandas seguintes ficam fora do suporte desta
correção. Use o resto da S41 com a mesma ordem da expansão e mantenha
o polo no orçamento correspondente. Os testes comparam a recorrência
de dois passos com duas integrações simples independentes, verificam as
fases de Fourier por Bessel cilíndrica em frequências fixas e exercitam
os limites de suporte no corte histórico. A prova do acoplamento
esparso deixa a positividade da cabeça completa em aberto.
