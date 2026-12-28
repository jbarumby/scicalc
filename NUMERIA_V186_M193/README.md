# NUMERIA V186 M193–S37

**As duas paridades têm piso positivo em toda a janela S37 e nas
extensões até a semilargura $161/100$.** Pelo argumento de extensão
por zero, o piso comum de $2^{-432}$ vale para $0<a\le161/100$,
com os termos aritméticos ativos na janela correspondente, no
domínio logarítmico da forma física. A largura total máxima
testada é $3{,}22$. Não se afirma que seja a maior possível.

Partimos da [M192R1–MANDL](https://github.com/jbarumby/scicalc/tree/768b7a70fba1c45d3570958719f60f155a8e2054/NUMERIA_V186_M192R1).
Os índices são contados de zero em cada paridade $p$, com graus $2j+p$.
Em $[-a,a]$, $E_{193}$ contém os índices 0 a 192 e $Q_{193}$ todos
os índices a partir de 193. A semilargura $a_{37}$ é o racional exato
de [S37-0.json](S37-0.json), campo `head.width`.

## Certificados nas três semilarguras

| Semilargura $a$ | Piso par | Piso ímpar | Potências primas | Peças de contato |
|---|---:|---:|---:|---:|
| $a_{37}\simeq 1{,}567747108$ | [$2^{-376}$](S37-0.json) | [$2^{-364}$](S37-1.json) | 13 | 27 |
| $8/5$ | [$2^{-416}$](pre25-0.json) | [$2^{-404}$](pre25-1.json) | 13 | 27 |
| $161/100$ | [$2^{-432}$](post25-0.json) | [$2^{-420}$](post25-1.json) | 14 | 29 |

A contribuição de $25=5^2$ começa em $a=\log(5)$, com contato
de medida nula na igualdade. Em $a=161/100$ o peso em cada sentido é
$\log(5)/5$. As entradas aritméticas com sinal do primeiro modo
ficam perto de $-0{,}00022475653$ no par e $+0{,}00067379884$ no ímpar.
O peso entra uma única vez por sentido, inclusive nos cruzamentos.

Os primeiros testes das duas extensões deram direções negativas
nos **minorantes**. Esta tabela separa o efeito das potências inversas
do resultado com a troca de reserva, sempre na mesma direção original.
Os números são aproximações dos intervalos nos certificados.

| $a$ e paridade | Índice fixado | Quociente inicial | Ganho só das potências | Quociente com potências e $s_1=2^{-54}$ |
|---|---:|---:|---:|---:|
| 1,60 par | 1 | −4,0170e−111 | +1,2046e−110 | +8,2580e−111 |
| 1,60 ímpar | 1 | −1,2252e−108 | +3,0005e−108 | +1,8308e−108 |
| 1,61 par | 3 | −4,8607e−100 | +9,5925e−100 | +4,9289e−100 |
| 1,61 ímpar | 2 | −1,0225e−102 | +2,2550e−102 | +1,2776e−102 |

Em 1,61 par, o teste em todas as direções com $s_1$ revelou **outra**
obstrução, no índice 0. O quociente do minorante ficou entre
$-2{,}178\cdot10^{-123}$ e $-2{,}177\cdot10^{-123}$.
A restrição aos índices a partir de 1 passou. Essa etapa está no
[commit bb3acdc](https://github.com/jbarumby/scicalc/commit/bb3acdc)
e no campo `first_refinement`. Nenhuma direção negativa aqui
implica negatividade da forma física.

Com $s_2=2^{-45}$, o quociente na segunda testemunha passou a
$+1{,}0042\cdot10^{-123}$ aproximadamente. O resíduo de Gram na
matriz par inteira de ordem 768 ficou abaixo de
$3{,}484\cdot10^{-196}$. A [prova, seção 7](PROOF.md) explica
a escolha da reserva e a substituição dos débitos.

## O que muda ao passar a 1050 modos

* A [auditoria](AUDIT.md) dá uma segunda prova do piso por meio de
  um quadrado completado com resíduo diádico. A [nova prova matricial](PROOF.md)
  escolhe os coeficientes de teste e mede o erro total da fatoração
  no minorante original. As duas provas compartilham os lemas da montagem.
* Na semilargura S37, o Schur físico após eliminar a cauda infinita
  domina $\operatorname{diag}(\delta_p I_{193},2^{-30} I_{857})$.
  As diagonais isoladas de $Q_{1050}$ superam $0{,}674$.
  Não é necessário mudar o corte da montagem física para obter esse resultado.
* A [ponte geométrica](BRIDGE.md) reconstrói os doze momentos,
  as 72.000 entradas históricas de J3600 e as coordenadas até 1050.
  Verifica o hash do arquivo histórico e confronta 5400 entradas por
  paridade com uma segunda avaliação. As cinquenta direções seguintes a
  $E_{1000}$ acrescentam dimensão à cabeça enriquecida. Destas, um
  subespaço de dimensão 38 é ortogonal à cabeça anterior.
* O polo físico tem uma componente estritamente não nula fora de cada
  cabeça enriquecida testada. Projetá-lo em 600, 1000 ou 1050 modos
  mais os momentos muda a forma física em menos de $2^{-12000}$
  em norma de operador. Para os canais físicos de S32 o operador
  de Birman–Schwinger tem norma menor que $1-\delta_p/22$.

A identificação do minorante histórico K400 com uma compressão
controlada da forma S37 exige justificar os blocos transformados,
os cruzados, as quadraturas, os termos localizados e as omissões.
O corte remoto de S30 continua sendo 3600. A conclusão sobre a
cabeça física está separada dos indicadores `S30_bridge`, `full_1050`,
`L2_certified`, `L3_certified` e `RH_certified`, todos `false`.
Nenhum cálculo pressupõe RH ou cobre semilarguras arbitrariamente grandes.

## Reprodução integral

Use o repositório nesta revisão, inclusive os diretórios históricos.
Execute a partir de `NUMERIA_V186_M193`, com Python 3.12 e python-flint 0.9.0.
Escolha uma pasta de saída nova.

```sh
python3.12 -m venv /tmp/num193
. /tmp/num193/bin/activate
python -m pip install python-flint==0.9.0
sha256sum -c SHA256SUMS
python -O verify193.py
python replay193.py --tests-only
python replay193.py --output ../reproduzido-m193 --compare
```

Os hashes e `verify193.py` verificam integridade e coerência.
Só o último comando reconstrói as seis matrizes, os testemunhos,
a geometria e o resumo. Ele autentica os insumos anteriores, roda
os testes em Python normal e otimizado e compara byte a byte os
oito arquivos JSON. O cálculo pode demorar várias horas em série.
Para dividir o trabalho, execute uma vez por setor com
`--sector S37-0`, `S37-1`, `pre25-0`, `pre25-1`, `post25-0` ou
`post25-1` e ao final com `--summarize`, sempre com o mesmo
`--output` e `--compare`. O resumo exige as seis saídas já
recalculadas. A execução recusa sobrescrever resultados.

O [fluxo no GitHub Actions](../.github/workflows/numeria-m96-m128.yml)
mantém as etapas anteriores. Seis trabalhos M193 independentes
alimentam a auditoria final junto com a dependência da M192R1.
Os testes incluem sinais, trocas de paridade, lacunas, duplicação de
débitos e adulteração. Em três semilarguras e duas paridades são
confrontadas 36 entradas arquimedianas com integração adaptativa,
150 entradas de translação com polinômios de correlação e 384 entradas
de Gram com primitivas.

Os registros usam extremos diádicos `[m,e]` para $m\,2^e$.
[RESULTS.json](RESULTS.json) indexa os certificados e seus SHA-256.
[evidence.json](evidence.json) registra pisos, projeções, polo, contatos
aritméticos e comparações independentes. [SHA256SUMS](SHA256SUMS)
abrange todos os documentos, scripts e resultados deste diretório.
