# NUMERIA V186 M53 · Translações localizadas e cauda infinita

Certificamos **80 modos pares e 80 ímpares** acoplados à cauda de índices $j\ge600$ de cada paridade. Para o prefixo de 53 modos pares o piso de Schur passou a $2^{-203}$. Cada teste cobre todas as direções no espaço indicado.

## Vetor de 53 modos do PR #135

O teste parte do último caso da [M45](https://github.com/jbarumby/scicalc/pull/135), quartic_balanced, no setor par. O vetor diádico tem última coordenada unitária. A montagem de referência reproduziu o quociente negativo do minorante, aproximadamente $-6,0630\times10^{-62}$. A redução necessária do débito naquela direção era de pouco mais de 0,459005%.

| Medida | Valor aproximado |
|---|---:|
| Débito anterior | 1,320900389895352e-59 |
| Débito após a correção | 6,276330958879507e-60 |
| Redução na direção original | 52,48444919168545% |
| Novo quociente do minorante | 6,872042944311867e-60 |

Os intervalos e as provas de fatoração estão nos arquivos [par](sector-0.json) e [ímpar](sector-1.json). A margem direcional mede um vetor específico. Os pisos da tabela abaixo são certificados por Cholesky em blocos com deslocamento positivo.

## Pisos por prefixo

| Modos | Schur par | Piso físico par | Schur ímpar | Piso físico ímpar |
|---:|---:|---:|---:|---:|
| 52 | $2^{-201}$ | 8,5055E-63 | $2^{-191}$ | 8,6272E-60 |
| 53 | $2^{-203}$ | 2,1030E-63 | $2^{-194}$ | 1,0695E-60 |
| 54 | $2^{-206}$ | 2,6050E-64 | $2^{-196}$ | 2,6546E-61 |
| 55 | $2^{-208}$ | 6,4612E-65 | $2^{-198}$ | 6,6025E-62 |
| 56 | $2^{-210}$ | 1,6029E-65 | $2^{-201}$ | 8,2168E-63 |
| 57 | $2^{-214}$ | 9,7443E-67 | $2^{-204}$ | 1,0160E-63 |
| 58 | $2^{-216}$ | 2,3660E-67 | $2^{-205}$ | 4,8795E-64 |
| 59 | $2^{-217}$ | 1,1488E-67 | $2^{-205}$ | 4,6922E-64 |
| 60 | $2^{-217}$ | 1,1161E-67 | $2^{-213}$ | 1,7666E-66 |
| 61 | $2^{-225}$ | 4,2400E-70 | $2^{-214}$ | 8,5429E-67 |
| 62 | $2^{-226}$ | 2,0642E-70 | $2^{-215}$ | 4,1423E-67 |
| 63 | $2^{-228}$ | 5,0375E-71 | $2^{-215}$ | 4,0322E-67 |
| 64 | $2^{-228}$ | 4,9222E-71 | $2^{-218}$ | 4,9220E-68 |
| 65 | $2^{-231}$ | 6,0269E-72 | $2^{-218}$ | 4,8237E-68 |
| 66 | $2^{-231}$ | 5,9268E-72 | $2^{-229}$ | 2,3178E-71 |
| 67 | $2^{-242}$ | 2,8503E-75 | $2^{-229}$ | 2,2872E-71 |
| 68 | $2^{-242}$ | 2,8183E-75 | $2^{-229}$ | 2,2693E-71 |
| 69 | $2^{-242}$ | 2,7954E-75 | $2^{-229}$ | 2,2555E-71 |
| 70 | $2^{-242}$ | 2,7840E-75 | $2^{-230}$ | 1,1265E-71 |
| 71 | $2^{-243}$ | 1,3901E-75 | $2^{-231}$ | 5,6044E-72 |
| 72 | $2^{-244}$ | 6,8961E-76 | $2^{-236}$ | 1,7318E-73 |
| 73 | $2^{-248}$ | 4,2560E-77 | $2^{-240}$ | 1,0668E-74 |
| 74 | $2^{-253}$ | 1,3078E-78 | $2^{-240}$ | 1,0490E-74 |
| 75 | $2^{-253}$ | 1,2837E-78 | $2^{-241}$ | 5,1425E-75 |
| 76 | $2^{-254}$ | 6,2758E-79 | $2^{-242}$ | 2,4610E-75 |
| 77 | $2^{-255}$ | 2,9967E-79 | $2^{-244}$ | 5,9072E-76 |
| 78 | $2^{-257}$ | 7,1644E-80 | $2^{-244}$ | 5,6959E-76 |
| 79 | $2^{-257}$ | 6,8867E-80 | $2^{-247}$ | 6,8919E-77 |
| 80 | $2^{-260}$ | 8,2992E-81 | $2^{-252}$ | 2,0928E-78 |

Os índices de Legendre $j$ correspondem aos graus $2j+p$. A maior compressão exclui os índices 80 a 599 no par e 80 a 599 no ímpar. Os índices 600 a 1049 já fazem parte da cauda infinita usada aqui. Para chegar à cabeça completa de 1.050 modos é preciso controlar o intervalo excluído e seus acoplamentos. A ponte com a S30 continua aberta. Os indicadores full_1050, S30_bridge, L2_certified, L3_certified e RH_certified permanecem falsos.

## Como o cálculo mudou

A M45 já usava a cota espacial global de 32.768 células e a correção do resolvente até a quarta ordem. Conservamos ambos. A M53 recupera parte da diferença positiva entre a cota espacial e as translações reais da cauda. São 36 pares de intervalos de largura 0,001, próximos aos contatos associados a 2, 3, 5, 7, 11 e 13. Todos os 13 termos aritméticos entram no operador. Os centros foram escolhidos com apoio de um diagnóstico exploratório e depois verificados em Arb.

O Gram das translações é calculado por comprimentos de interseção. Descontadas as linhas de 0 a 5999, a norma ao quadrado na cauda exterior é limitada por 13/64 de $c^2$ no par e 13/64 no ímpar. A atualização por Woodbury inclui esse custo. O campo control usa a mesma montagem de 80 modos sem a atualização e com o piso exterior integral. O campo M45_reference volta à dimensão angular de 54 modos para a comparação histórica.

- [Prova e normalizações](PROOF.md)
- [Montagem física](assembly.py), [controle das translações](localize.py) e [cálculo de Schur](m53.py)
- [Testes](test_m53.py) e [verificação racional dos registros](verify53.py)

## Reprodução

Use Bash, Python 3.12 e python-flint 0.9.0. Execute a partir da pasta NUMERIA_V186_M53.

~~~bash
python -m pip install python-flint==0.9.0
python -O verify53.py
bash reproduce.sh --tests
bash reproduce.sh
~~~

O verificador racional confere consistência, sinais, dimensões e pisos registrados. A opção de testes executa os nove testes da M53, oito da M45 e cinco da M31, em Python normal e otimizado. O comando completo refaz os cálculos com Arb a 1024 bits nos dois modos, verifica os hashes das entradas e compara os JSONs e logs byte a byte. Cada extremo dyadic, lo ou hi usa a convenção $[m,e]=m\,2^e$. O campo display serve para leitura.

O pacote portátil inclui o ZIP da M45 e dentro dele o da M31. A reprodução na árvore do GitHub usa as pastas das etapas anteriores. O cálculo dispensa conexão após instalar a dependência.
