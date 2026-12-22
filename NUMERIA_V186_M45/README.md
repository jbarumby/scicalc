# NUMERIA V186 M45 · Schur físico com a cauda infinita Q600

O prefixo de **45 modos pares** foi certificado em todas as direções. O cálculo mantém a largura racional do [PR #134](https://github.com/jbarumby/scicalc/pull/134), os 13 termos aritméticos, os polos e a cauda de Legendre de índices $j\ge600$ por paridade. O avanço vem de uma estimativa do resolvente, de uma cota espacial mais precisa e do ajuste final do parâmetro de Young.

## Comparação no vetor original

Usamos o mesmo vetor diádico de 45 coordenadas do arquivo result-0.json da M31. A cabeça tem quociente de Rayleigh de aproximadamente $1{,}1820918822\times10^{-54}$. A queda necessária do limite superior do débito cruzado nessa direção era de pouco mais de 1,21604997%. A última coluna corresponde a todas as direções do prefixo.

| Variante | Queda direcional do débito | Quociente do minorante | Piso de Schur em 45 |
|---|---:|---:|---:|
| M31 reproduzida | referência | $-1{,}45518\times10^{-56}$ | inconclusivo |
| Ordem 1 com as ligações recuperadas | 0,1933% | $-1{,}22392\times10^{-56}$ | inconclusivo |
| Ordem 2 | 3,0450% | $+2{,}18865\times10^{-56}$ | $2^{-187}$ |
| Ordem 2 e cota espacial refinada | 6,3979% | $+6{,}20085\times10^{-56}$ | $2^{-186}$ |
| Ordem 4 e cota espacial refinada | 7,3433% | $+7{,}33215\times10^{-56}$ | $2^{-186}$ |
| Ordem 4, cota refinada e Young ajustado | 7,7038% | $+7{,}76358\times10^{-56}$ | $2^{-186}$ |

A cota espacial caiu de cerca de 4,702518 para 4,690152 por arredondamento superior a seis casas. Os percentuais acima medem a redução do majorante cruzado no mesmo vetor. A prova em todas as direções usa a Cholesky dirigida do minorante de Schur. Nenhum percentual é usado como desconto.

## Pisos finais com a cauda infinita

| Modos por paridade | Schur par | Schur ímpar |
|---:|---:|---:|
| 44 | $2^{-183}$ | $2^{-173}$ |
| 45 | $2^{-186}$ | $2^{-174}$ |
| 46 | $2^{-186}$ | $2^{-178}$ |
| 47 | $2^{-190}$ | $2^{-182}$ |
| 48 | $2^{-195}$ | $2^{-182}$ |
| 49 | $2^{-195}$ | $2^{-185}$ |
| 50 | $2^{-197}$ | $2^{-187}$ |
| 51 | $2^{-201}$ | $2^{-190}$ |
| 52 | $2^{-203}$ | $2^{-191}$ |
| 53 | inconclusivo | $2^{-197}$ |
| 54 | inconclusivo | $2^{-197}$ |

O piso físico, após a congruência de Schur, é pelo menos $1{,}9681\,10^{-58}$ para 45 modos pares. Para os maiores prefixos aprovados, os pisos físicos são $1{,}3841\,10^{-63}$ em 52 pares e $8{,}4791\,10^{-62}$ em 54 ímpares. O ensaio termina em 54. Os índices 52 a 599 no par e 54 a 599 no ímpar seguem fora dessas duas compressões. A ponte S30, a cabeça completa em 1050 e L2, L3 e RH seguem abertas.

## Próximo teste

O ajuste de Young deixa positivo o primeiro testemunho par em 53 modos. O verificador racional comprova nesse vetor uma margem acima de $5{,}6\,10^{-62}$. Refazer a fatoração revelou outra direção negativa do minorante em 53, com quociente próximo de $-6{,}0630\,10^{-62}$. Ela está em sector-0.json, caso quartic_balanced, campo next_failure.dyadic_direction.

O limite do débito cruzado nessa nova direção é cerca de $1{,}32090\,10^{-59}$. Uma redução superior a 0,45901% do total eliminaria esse déficit direcional. As linhas 600 a 5999 respondem por mais de 99,9% do débito. A prioridade é refinar essas linhas ou o inverso que as pondera e repetir a certificação matricial. Um quociente negativo do minorante não estabelece negatividade da forma física.

## Reprodução

Use Linux, Bash, Python 3.12 e python-flint 0.9.0 com FLINT 3.6.0. Na raiz desta etapa execute os comandos desejados.

~~~bash
python -m pip install python-flint==0.9.0
python -O verify.py
bash reproduce.sh --tests
bash reproduce.sh
~~~

O primeiro verificador confere a aritmética dos registros com frações exatas. A opção de testes executa os oito testes novos e os cinco de M31 nos dois modos de Python. O comando completo também recalcula os setores em Arb, compara os resultados JSON e os logs byte a byte e não requer conexão após instalar a dependência. O ZIP portátil inclui o pacote M31. Na árvore do GitHub o script usa os arquivos já presentes na branch de base. A prova do pacote anterior está no arquivo PROOF.md dentro do ZIP M31.

Os números de cada campo dyadic e dos extremos lo e hi usam o formato [m,e] para $m\,2^e$. Os campos display são aproximações. Os casos M31, linear, quadratic, quadratic_refined, quartic_refined e quartic_balanced isolam as mudanças em sequência. Os controles de ordem zero a dois só registram os tamanhos testados nesses controles.

- [Prova](PROOF.md) e [cálculo dos setores](m45.py)
- [Resolvente](resolvent.py) e [cota espacial](cap.py)
- [Par](sector-0.json) e [ímpar](sector-1.json)
- [Verificador](verify.py) e [testes](test_m45.py)
