# NUMERIA V186 M192R1–MANDL

**A lacuna fecha nas duas paridades na janela S37.** Para a semilargura
racional S37 e no domínio logarítmico da [demonstração](PROOF.md),
a forma física tem piso positivo em $E_{193}\oplus Q_{193}$.
O índice 192, de grau 384 no setor par e 385 no ímpar, passou para a
cabeça exata. Os índices de cada paridade são $j=0,1,\ldots$, com
graus $2j+p$. A cauda infinita começa em $j=193$.

| Setor | Piso físico certificado | Intervalo exterior para $\sigma$ final | Certificado |
|---|---:|---:|---|
| Par | $2^{-376}$ | 0,0003235966388127764 a 0,0003235966388127765 | [sector-0.json](sector-0.json) |
| Ímpar | $2^{-364}$ | 0,0013505935826556225 a 0,0013505935826556226 | [sector-1.json](sector-1.json) |

O complemento de Schur usa a coordenada 192 fixada em 1. Seu tamanho
depende dessa normalização. A última Cholesky com deslocamento fornece
o piso na norma física. Consulte os extremos diádicos e hashes em
[RESULTS.json](RESULTS.json). Os indicadores `S30_bridge`, `full_1050`,
`L2_certified`, `L3_certified` e `RH_certified` permanecem `false`.
O resultado vale somente para a forma S37 e a largura autenticada.

## Comparação com a M192

A [M192 de 713d8e1](https://github.com/jbarumby/scicalc/tree/713d8e112d8eb22a35aed4df077e2c526141951f/NUMERIA_V186_M192)
certifica $E_{192}\oplus Q_{193}$. Preservamos o pacote inteiro.
Também reconstruímos a tentativa M192 sem lacuna, com $J=192$.
A tabela mostra valores aproximados de $\sigma$ após minimizar
nas outras 599 coordenadas.

| Minorante | Par | Ímpar |
|---|---:|---:|
| M192 sem lacuna, cabeça 192 | −0,144870648906 | −0,146273792864 |
| Cabeça 193, 832 testes deslocados, $y=1/64$ | −0,079794316706 | −0,076008563303 |
| Cabeça 193, 864 testes de translação e 96 logarítmicos, $y=1/128$ | +0,000323596639 | +0,001350593583 |

O sinal negativo das duas primeiras linhas é do **minorante**.
As direções inteiras e seus quocientes documentam por que uma troca
de precisão sozinha seria insuficiente. A última linha tem três
verificações de positividade por setor, na métrica auxiliar de ordem
960, no bloco complementar de ordem 599 e na matriz reduzida de ordem
600. A identidade residual limita $\sigma$ pelos dois lados usando
a matriz intervalar original.

### O que melhorou

Na direção antiga, a parcela logarítmica baixa descartada na M192
valia cerca de 0,16990 e 0,17311. A parcela da reserva disponível
era da ordem de $10^{-5}$. Isso motivou recuperar o resto positivo
da desigualdade do resolvente de sexta ordem. Usamos 96 colunas
do resto e conservamos seus acoplamentos com as bandas altas e o
exterior no mesmo problema variacional das translações.

Abaixo, a direção antiga é mantida fixa com coordenada 192 igual a 1.
As três primeiras linhas são avaliações sucessivas da forma reduzida
a $y=1/64$. A última inclui nova otimização dos coeficientes auxiliares.

| Ensaios na direção histórica | Par | Ímpar |
|---|---:|---:|
| 832 translações na nova geometria | −0,01383726 | −0,01007413 |
| Com os 96 testes logarítmicos | +0,02738152 | +0,02903617 |
| Com mais 32 translações | +0,02748403 | +0,02925373 |
| Com $y=1/128$ | +0,02748465 | +0,02925472 |

A mudança conjunta de cabeça, corte, reservas e espaço de testes na
primeira etapa não permite atribuir todo o ganho a uma só parcela.
O campo `local_effects_on_historical_direction` isola os efeitos
diretos nos blocos de cabeça e faixa baixa em $J=193$, antes da
resposta das bandas eliminadas. Os valores abaixo são aproximados.

| Efeito direto | Par | Ímpar |
|---|---:|---:|
| Substituir a perda clássica pelas potências inversas | +1,085e−3 | +9,676e−4 |
| Melhorar a constante de Binet | +6,562e−10 | +6,971e−14 |
| Mudar a reserva de $2^{-16}$ para $2^{-30}$ | +2,391e−5 | +2,139e−5 |
| Contribuição assinada das 210 entradas de fronteira | −2,250e−7 | −2,165e−7 |

A última linha já está no cruzado. Esses números não são somados
ao complemento de Schur. O campo `changes` contém as diferenças
intervalares de $\sigma$ entre os três minorantes efetivamente testados.

## Reprodução e verificação

Use Python 3.12 a partir deste diretório, em um checkout completo da
branch e com um diretório de saída novo.

~~~sh
python -m pip install python-flint==0.9.0
sha256sum -c SHA256SUMS
python -O check_r1.py
python replay_r1.py --tests-only
python replay_r1.py --output ../mandl-results --compare
~~~

A última linha executa os dois setores em série. Para executá-los em
processos separados use `--parity 0` e `--parity 1` com a mesma pasta
de saída. Depois use `python replay_r1.py --summarize --output ../mandl-results --compare`.
O [workflow](../.github/workflows/numeria-m96-m128.yml) faz isso em
duas tarefas paralelas e uma tarefa de auditoria que baixa os dois
artefatos, recalcula Binet e compara também o resumo byte a byte.

O lançador fixa o SHA-256 do manifesto M192 e verifica a cadeia anterior
até os arquivos de entrada S37 a S44. As etapas trabalham em diretórios
temporários e não substituem certificados existentes.

* `variational.py` reconstrói a obstrução, limita os resíduos e certifica os pisos.
* `binetaudit.py` verifica 45 números de Bernoulli, 22 momentos, 20 ordens e as correções de fronteira. `improved.py` aplica o resto nos painéis de frequência.
* `recovery.py` monta a cauda e resolve a otimização matricial conjunta. `report.py` gera os certificados e o comparativo.
* `check_r1.py` verifica relações exatas, partições, sinais, débitos, vinculação e escopo. Cada par `[m,e]` representa $m 2^e$. Os textos decimais são para leitura.
* `test_math.py` e `test_records_r1.py` exercitam identidades, sinais, adulterações, lacunas e duplicações com e sem otimização do Python.

A validação estrutural sozinha não demonstra a positividade. A reprodução
integral recalcula a aritmética Arb e exige igualdade de todos os bytes.
A referência a Mandl descreve a motivação das identidades fornecidas no
pedido. O PDF excedeu o limite de transferência e as páginas indicadas
não foram conferidas diretamente.
