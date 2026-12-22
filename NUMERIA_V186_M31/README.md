# NUMERIA V186 · M31 · piloto físico com Q600

O teste de todas as direções do prefixo de 31 passa em ambas as paridades. O prefixo de 32 inclui o índice 31 quando a contagem começa em zero e passa também. Com a cota tridiagonal a Cholesky dirigida certificou até 44 modos pares e 47 ímpares, cada cabeça acoplada a toda a cauda a partir de 600. São dois setores independentes da forma física S37, na largura racional histórica. O intervalo de índices entre a cabeça e 599 permanece excluído.

| Modos por paridade | Schur par | Schur ímpar |
|---:|---:|---:|
| 31 | $2^{-144}$ | $2^{-136}$ |
| 32 | $2^{-148}$ | $2^{-138}$ |
| 36 | $2^{-160}$ | $2^{-149}$ |
| 40 | $2^{-171}$ | $2^{-162}$ |
| 44 | $2^{-183}$ | $2^{-174}$ |
| 45 | inconclusivo | $2^{-174}$ |
| 46 | inconclusivo | $2^{-181}$ |
| 47 | inconclusivo | $2^{-182}$ |
| 48 | inconclusivo | inconclusivo |

Os pisos físicos de 31 modos são pelo menos $1{,}1095\,10^{-45}$ e $2{,}8137\,10^{-43}$, respectivamente. Os maiores prefixos aprovados dão pisos físicos de $1{,}3549\,10^{-57}$ no par e $2{,}4940\,10^{-57}$ no ímpar. O controle diagonal passa em 36 e a análise a deslocamento zero encontra a primeira direção negativa em 38 e 39. A mudança decisiva no teste de 40 é manter a contribuição positiva entre graus vizinhos da mesma paridade.

## O que foi comparado

O cálculo parte do [PR #133](https://github.com/jbarumby/scicalc/pull/133), commit ef72a852a41fb9891ab349639da4030d5d836102. O replay do piloto S44 de oito bandas reproduziu MOVED_CUT_REFINED_PROGRESS.json byte a byte. O novo cálculo troca os pisos por bandas por uma cota obtida da primitiva de Legendre e de uma identidade integral para o logaritmo. A referência interna aplica o último corte em 3000. A variante principal preserva os sinais até 5999 e limita o restante infinito por Parseval e pelo Gram angular. A referência interna já passa em 31.

Em duas direções diádicas locais de 31 modos, o débito exclusivamente aritmético de índices a partir de 3000 caiu pelo menos 24,176% no par e 24,142% no ímpar. A redução uniforme certificada no teste matricial de 31 é 0,16% por paridade. A razão direcional não é usada como desconto na matriz. Os hashes disponíveis do cálculo externo até E30 não fornecem o vetor original do modo 31. O déficit externo de aproximadamente $5\,10^{-41}$ e a meta de 3,44% naquela direção específica não foram reproduzidos.

## Fronteira

O minorante tridiagonal tem quocientes negativos próximos de $-1{,}4552\,10^{-56}$ em 45 modos pares e $-6{,}3271\,10^{-55}$ em 48 ímpares. As respectivas cabeças têm quocientes positivos nas mesmas direções. Isso identifica uma limitação da estimativa do cruzado. Os vetores estão em results com links igual a true, no campo diagnostic.dyadic_direction. Cada par [m,e] representa $m\,2^e$. A prioridade seguinte é melhorar o controle do inverso da cauda na direção de 45 modos pares e repetir a Cholesky em todas as direções.

A ponte com a S30, a cabeça completa de 1050 modos, L2, L3 e RH seguem abertas. Não há hipótese de RH. Esta etapa é independente da numeração de desenvolvimentos posteriores à S44.

## Reprodução

Use Python 3.12, python-flint 0.9.0 com FLINT 3.6.0 e Bash em Linux. Execute na pasta deste arquivo.

~~~bash
python -m pip install python-flint==0.9.0
bash reproduce.sh
~~~

O script confere os hashes, descompacta os cinco pacotes numa pasta temporária, repete o piloto S44 e executa cinco testes e a certificação nas duas paridades em Python normal e com -O. Compara os JSON e logs byte a byte. O ZIP portátil traz as entradas 37.zip e 41.zip a 44.zip. Na árvore do GitHub o script localiza os mesmos arquivos nos caminhos originais da S44. Os hashes estão em INPUTS.sha256.

- [Demonstração e normalizações](PROOF.md)
- [Código Arb](certify.py) e [testes](test_m31.py)
- [Resultados pares](result-0.json) e [ímpares](result-1.json)
