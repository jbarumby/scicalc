# Pilotos com início do complemento em J

Os ensaios preservam a semilargura histórica e a forma física da S43.
O espaço de cada teste é E_h mais Q_J, nas coordenadas ortonormais de
Fourier–Legendre de uma paridade. O índice N=1050 permanece como uma
fronteira interior de Q_J. As direções de h a J−1 ficam fora do teste.

## Pisos da cauda e débito de Schur

O programa verifica todos os membros do pacote S37 e reproduz o
certificado de quatro bandas a partir do registro intermediário
fixado pelo seu SHA-256. Para cada limiar de frequência s, o traço
de concentração certificado limita a energia abaixo de s no bloco
de graus posteriores. Aplicar Young com theta=1/65536 à soma dos
dois blocos dá um crédito 1−(1+1/theta)g no bloco posterior e uma
perda theta no anterior. Cada crédito e perda é multiplicado pelo
incremento dirigido da envoltória de Binet. A soma dos degraus, com
o piso de base do respectivo J, dá pisos positivos d_i de T_J em
ordem de Löwner. A ordem inversa majora T_J^(-1) pela soma das
projeções de banda multiplicadas por 1/d_i.

Em cada linha capturada, o cruzado é a diferença assinada entre
o logaritmo arquimediano e a resposta da soma de translações.
As linhas são montadas uma vez por paridade e suas fatias formam
os Grams das diferentes bandas. A ordem da expansão é 20. Os
graus de E_h e Q_J estão separados por mais de 40 nas dimensões
testadas, o que anula os cruzados das potências inversas. A ordem
e o suporte são conferidos pelo módulo `inverse_power.py`.
Na última banda, o Gram aritmético vem da diferença entre o
Gram de todas as translações e a energia já projetada. A cota
angular para o logaritmo segue a S44, com posto 20. Young com
y=1/64 combina os dois Grams da última banda.

A cota da S41 para o resto da digama usa agora primeiro grau
n=2J+p e corte de frequência 500. Em [0,1], Poisson e os pesos
da normalização de Legendre dão uma soma geométrica com razão
limitada por a^4/((2n+1)(2n+3)^2(2n+5)), verificada menor que
1/2. A monotonicidade da parte real da digama e a cota de log
dão um majorante escalar t^(-40)(11+sum|c_j|) para o resto.
Em [1,500], usa-se a cota do resto da S41 e a concentração
evanescente dirigida. Acima de 500, usa-se a cota uniforme
C/500^42 e a isometria de Fourier.

A norma do cruzado do polo é no máximo
`4 a exp(a) (a/2)^(2J)/(2J)!`. Ela segue da aproximação de
e^(x/2) por Taylor até grau 2J−1 e do produto das normas
da parte projetada e da parte exterior. O polo da cabeça
permanece com seu sinal por paridade. Na cauda, o piso de base
já contém a sua diagonal quando ela é negativa. No cruzado,
o resto da digama e o polo são cobrados uma vez por Young
com nu=1/256, após os Grams assinados. O teste usa o piso da
primeira banda para a parcela escalar do resto.

A verificação testa o deslocamento físico da matriz suficiente
H−G pela congruência diádica dirigida ou pelo Schur recursivo.
Um piso de Schur sigma e uma cota g para a norma de G dão o
piso físico min(sigma,d_0)/(1+sqrt(g/d_0))^2. O argumento usa
T_J^(-2) ≤ T_J^(-1)/d_0 e a norma da transformação triangular
de eliminação.

## Ensaios dirigidos

Na partição inicial com quatro bandas, os seis testes chegaram
a h=16 e ficaram inconclusivos. O primeiro prefixo não resolvido
foi 1/1/14 no par e 1/1/11 no ímpar, para J=544/550/600.
Cada testemunho diádico tem quociente estritamente negativo
para a matriz suficiente H−G e estritamente positivo para a
cabeça física ao longo do mesmo vetor. As sobras da digama e
do polo estão registradas separadamente. Em J=600, o resto
arquimediano é menor que 2,57·10^−75 nas duas paridades, e o
polo menor que 5,90·10^−3302. A obstrução observada pertence
ao majorante empregado para o cruzado. O Schur exato permanece
sem decisão nesses casos. [Recintos](MOVED_CUT.json)

Para J=600, a nova divisão acrescenta os cortes 650, 700, 800
e 900 com limiares 800, 865, 990 e 1110. Preserva os três degraus
posteriores e os dois pesos de Young dos cruzados.
Os testes de h=16 passaram em ambas as paridades. Os pisos
de Schur foram 2^−85 e 2^−80. Os pisos físicos são pelo menos
1,0248·10^−27 e 3,2459·10^−26. Python normal e Python com
`-O` produziram o mesmo JSON.
[Recintos do primeiro ensaio refinado](MOVED_CUT_REFINED.json)


Na progressão refinada, uma única montagem com 32 colunas por
paridade revalidou o prefixo 16. O teste seguinte, de 24 modos,
ficou inconclusivo nas duas paridades. A primeira falha ocorreu
no prefixo 24 para o par e no prefixo 20 para o ímpar. Em
ambos, a maior parcela do débito ao longo do testemunho
é a banda de modos [600,650), com um limite inferior que
supera o limite superior de cada outra parcela.

| Paridade | Quociente do minorante no testemunho, aproximadamente | Débito de [600,650), aproximadamente |
| --- | ---: | ---: |
| Par | −5,18365·10^−37 | 7,85186·10^−35 |
| Ímpar | −1,88066·10^−29 | 2,59723·10^−28 |

Os extremos diádicos do JSON certificam ambos os sinais
negativos. A progressão encerrou antes do gate de 32 modos.
[Recintos e parcelas direcionais](MOVED_CUT_REFINED_PROGRESS.json)

## Reprodução

Use os mesmos caminhos para as dependências S37, S41 e S42 da
reprodução S43. Os JSONs intermediário e de quatro bandas vêm
da S44. Execute da raiz do pacote.

```sh
python -m NUMERIA_V186S44.moved_cut \
  --s37 /path/to/S37 --bands NUMERIA_V186S44/FOUR_BANDS.json \
  --intermediate NUMERIA_V186S44/INTERMEDIATE_TAIL.json --out moved-cut.json
python -m NUMERIA_V186S44.moved_cut_refined \
  --s37 /path/to/S37 --bands NUMERIA_V186S44/FOUR_BANDS.json \
  --intermediate NUMERIA_V186S44/INTERMEDIATE_TAIL.json --out refined.json
python -O -m NUMERIA_V186S44.moved_cut_refined \
  --s37 /path/to/S37 --bands NUMERIA_V186S44/FOUR_BANDS.json \
  --intermediate NUMERIA_V186S44/INTERMEDIATE_TAIL.json --out refined-O.json
cmp refined.json refined-O.json
```

Para reproduzir a progressão, acrescente `--targets 16 24 32` aos
comandos `moved_cut_refined` e use nomes de saída próprios.
