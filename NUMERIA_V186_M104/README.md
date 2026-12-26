# M104 · absorção matricial independente

Base de cálculo: commit afc4a75108c606b0d8c4ce038075e07cb800d2f2.
A árvore dessa revisão contém M31, M45 e M53. Não há pacote identificado
como M104R4 nessa árvore. Esta experiência deriva da prova M53 e não
autentica o pacote externo nem confirma equivalência com a proposta R5.

## Reprodução

Use Python 3.12 e instale `python -m pip install python-flint==0.9.0`.
Nesta pasta, execute `python replay.py test` e
`python replay.py 104 --output resultados`. A opção 53 recalcula a
referência M53 e exige igualdade byte a byte. Os modos 112, 120 e 128
são para execução sucessiva após o fechamento da dimensão anterior.

O lançador resolve o destino antes de trocar de diretório, usa o mesmo
interpretador em subprocessos isolados e verifica os hashes SHA-256 dos
manifestos M31, M45 e M53, dos arquivos listados e dos cinco arquivos ZIP.
As referências de integridade vêm do commit base. Para evitar conversão
de finais de linha, faça o checkout com core.autocrlf=false.
A verificação de hashes não demonstra autoria.

## Estimativa

Adotamos as hipóteses e a notação de [M53](../NUMERIA_V186_M53/PROOF.md).
Usamos quatro intervalos de largura 1/1000 de cada lado dos centros
associados a 5, 7, 3, 11, 13, 2, 17 e 19, com a reflexão de paridade.
A rotina columns verifica suporte e separação inclusive pelas translações.
Para as 64 colunas obtidas, a identidade de Parseval fornece
$R=Z_t^*Z_t=G_{total}-Z^*Z$, onde Z inclui todos os índices abaixo de 6000.
Defina $T=cI+2R/f$. Para $x=Z_b^*u$ e qualquer vetor real w, completar
quadrados nas duas parcelas dá

$$
c^{-1}\\|x+Z_t^*v\\|^2+(f/2)\\|v\\|^2
\\ge 2w^*x-w^*Tw .
$$

De fato, na primeira parcela usa-se o teste w e na segunda o teste
$-Z_t w$. Tomando $w=T^{-1}x$ obtemos a correção $Z_b T^{-1} Z_b^*$.
O outro meio piso exterior fica disponível para o débito M53.
Na fórmula de Woodbury substituímos $\\tau I$ por T, preservando os
termos fora da diagonal. Conferimos por Cholesky intervalar tanto T
quanto $T+Z_b^*D^{-1}Z_b$ antes da resolução em bolas.

Cada aprovação refere-se somente a $E_h\\oplus Q_{600}$ na forma S37.
Os modos de h a 599 ficam excluídos. O maior grau mesmo ou ímpar
até M128 satisfaz $255+40<1200$. Uma falha de positividade do
minorante não refuta a positividade do operador físico.
L2, L3 e RH permanecem false.

## Fatoração com desconto do erro

A montagem usa 1536 bits, mantendo a recorrência auxiliar M31 e a
comparação histórica M45 a 1024 bits. Para cada minorante intervalar M
formamos o ponto médio simetrizado A copiando o triângulo inferior.
Se $e=\|M-A\|_\infty$ é majorado por somas de módulos por linha, a
simetria do erro exato dá $M_{exato}\succeq A-eI$. Usamos a fatoração
intervalar a 3072 bits em $A-eI$. A testemunha de cada prefixo inclui a
cota de erro e os pivôs. Um vetor de diagnóstico é sempre testado
na matriz intervalar original.

## Sexta ordem

A variante seguinte usa a mesma prova do [resolvente M45](../NUMERIA_V186_M45/PROOF.md)
com m=6. O resto é positivo por cálculo funcional. O teste integral foi
adaptado de test_m45 para oito coordenadas e seis termos. A cota espacial
usa 131072 células com 32 iterações e verificação inteira das linhas.
A comparação com o testemunho histórico M45 permanece no commit 785f44a,
pois aquele cálculo requer a cota antiga. Em ordem seis a matriz de
64 colunas fecha a paridade par e chega a 102 na ímpar.

## Fechamento M104

| Paridade | h | Colunas | Largura | Piso físico arredondado para baixo |
|---|---:|---:|---:|---:|
| par | 104 | 64 | 1/1000 | 1,1281e-92 |
| ímpar | 103 | 64 | 1/850 | 1,8820e-88 |
| ímpar | 104 | 64 | 1/850 | 9,2509e-89 |

O caso ímpar de largura 1/1000 no commit 239c331 chegou a 102.
A subdivisão em 128 colunas de largura 1/2000 certificou 104.
O ensaio com 64 colunas de largura 1/1800 chegou a 92.
O ensaio de largura 1/850 reaproveitou a montagem e o resolvente da
mesma paridade, independentes das caixas, e recalculou os dois Grams,
a absorção e todos os testes de prefixo. A separação estrita continua
verificada com essa largura. O lançador refaz a montagem desde o início.

Execute `python verify.py sector-104-0.json sector-104-1.json` para testar
a estrutura e os sinais. A verificação aritmética requer replay.py.
Os arquivos JSON contêm todas as linhas de 52 a 104. As dimensões maiores
usam oito intervalos de cada lado com largura 1/2000.
