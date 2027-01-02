# NUMERIA V186 M196 · Controle variacional do resolvente

**A forma física S37 é positiva nas duas paridades até a semilargura
$1{,}72+2^{-551}$, com a cauda infinita inteira.** A montagem de 1,72
inclui 31 nos dois sentidos, de peso $\log(31)/\sqrt{31}$ em cada um.
O resultado não pressupõe RH.

| Semilargura $a$ | Piso par | Piso ímpar | Método |
|---|---:|---:|---|
| $169/100$ | $2^{-536}$ | $2^{-472}$ | [M195 preservada](../NUMERIA_V186_M195/PROOF.md) |
| $171/100$ | [$2^{-536}$](certificates/171-0.json) | [$2^{-524}$](certificates/171-1.json) | Ordem reduzida 1728 |
| $43/25$ | [$2^{-536}$](certificates/balanced-0.json) | [$2^{-524}$](certificates/172-1.json) | Ordem reduzida 1856 |
| $43/25+2^{-551}$ | $2^{-537}$ | $2^{-537}$ | [Extensão de largura](UNIFORM_EXTENSION.md) |

Cada piso vale por inclusão para todas as semilarguras menores do mesmo
setor. Conservam-se as cotas anteriores quando mais fortes.

## O que mudou

* **Montagem física.** A [prova](PROOF.md) mantém 256 modos exatos,
  512 colunas logarítmicas, 2048 testes de translação, resolvente de
  sexta ordem e controle exterior até infinito. Em [1,72 par](certificates/172-0.json)
  o Schur no índice 0 era negativo no minorante. Uma única troca de
  reserva $2^{-49}\to2^{-54}$ corrigiu esse setor, com nova montagem
  e novo Gram. O valor físico do polinômio que testemunhava a falha é
  positivo. Veja [resultados](RESULTS.json) e [diagnóstico](FAILURE_DIAGNOSTICS.json).
* **Resolvente.** Para $L=2a$ fixo com piso físico positivo,
  $x=\log(1/h)$ e cruzado $C$ da faixa adjacente de largura $h$,
  [WEIGHTED_RESOLVENT](WEIGHTED_RESOLVENT.md) determina o limite exato
  de $x\|C^*A_L^{-1}C\|$ e prova $\|C^*A_L^{-1}C\|<8{,}4/x$
  para $3{,}22\le L\le3{,}44$ e $x\ge850$ com os pisos certificados.
  A perda local por unidade de **largura total** cai de 16384 para 7800.
  [Douglas](DOUGLAS_FACTORIZATION.md) trata domínio, núcleo, supremo
  e precondicionamento. A [redução global](UNIFORM_EXTENSION.md)
  isola os canais finitos que ainda requerem controle ponderado.
* **Obstrução.** A [prova espectral](SPECTRAL_OBSTRUCTION.md) dá
  $\lambda_p(L)\le\exp(-4e\,e^L+O(L^2))$ em ambas as paridades.
  Identifica o custo infinitesimal de baixa energia como derivada
  de uma soma de logaritmos espectrais. A lei auxiliar em $t^2$
  falha para o passo escolhido. O [cálculo harmônico](HARMONIC.md)
  mede o resolvente em uma compressão independente, mantendo a faixa
  de entrada inteira.
* **Aritmética.** [ARITHMETIC_DEFICIT](ARITHMETIC_DEFICIT.md) demonstra
  que o limite ordinário de $\log(1+A(T))/T$ é a distância horizontal
  suprema dos zeros não triviais à reta crítica. A ligação com o custo
  de Schur em dois suportes é explícita. O cálculo até $T=15$ abrange
  1.106.337 nós. A taxa nula permanece aberta.
* **Histórico.** [S30_BRIDGE](S30_BRIDGE.md) demonstra M128 para M96
  por restrição com $Q_{600}$ fixo, uma reserva adicional de $1/16$
  nessa cauda e $\|\mathcal E_7 f\|^2\le529W[f]$ para o canal discreto
  GL144. A identificação de K400 continua condicional.

[OPEN_PREMISES](OPEN_PREMISES.md) discrimina os obstáculos.
`S30_bridge`, `full_1050`, `arbitrary_windows_certified`,
`L2_certified`, `L3_certified` e `RH_certified` ficam em `false`.

## Reprodução

Use o repositório com as etapas anteriores preservadas, ou o pacote
completo de reprodução, em Linux de 64 bits. Na raiz do repositório,

```bash
python3.12 -m venv /tmp/numeria196
source /tmp/numeria196/bin/activate
python -m pip install python-flint==0.9.0
cd NUMERIA_V186_M196
sha256sum -c SHA256SUMS
python -O verify.py
./reproduce.sh --tests-only
./reproduce.sh --output ../m196-novo
```

O diretório de saída deve ficar fora das fontes da M196, com destinos
ainda não criados. A última chamada refaz todos os cálculos e requer
várias horas. Como alternativa, em um segundo diretório vazio, execute
o mesmo trabalho por setores independentes.

```bash
for s in 171-0 171-1 172-0 172-1 balanced-0 reserve-0 reserve-1
do
  ./reproduce.sh --sector "$s" --output ../m196-partes
done
./reproduce.sh --summarize --output ../m196-partes
```

Cada tarefa `reserve-p` produz a reserva e o canal da mesma paridade.
O [workflow](../.github/workflows/numeria-m96-m128.yml) distribui os
sete cálculos e reúne os nove certificados de matrizes. A auditoria
também depende da M195. Ela executa os [testes](tests/test196.py) normais
e com `-O`, recalcula [analysis.json](certificates/analysis.json) e
os dois relatórios. Os **12 JSON** são comparados byte a byte.
O verificador rápido checa os hashes, a cobertura, relações racionais e
a auditoria escalar da ponte. Ele não reproduz as grandes matrizes.
A base é o commit `59fe94461f573812e71e1f237cc3e20348d4f46b`.
A [execução de referência](https://github.com/jbarumby/scicalc/actions/runs/52658794566)
registra 36 tarefas aprovadas.

## Interpretação dos arquivos

Os pares diádicos `[m,e]` representam $m\,2^e$. Decisões usam
extremos dirigidos ou racionais exatos. Exibições decimais servem para
leitura. A referência de integridade é o manifesto no commit publicado.

| Estado | Critério |
|---|---|
| `certified_positive` | Gram com resíduo certificado no domínio indicado e, para cada novo setor completo, Schur estritamente positivo |
| `negative_direction_of_minorant` | Quociente dirigido negativo do minorante sem deslocamento, com vetor e parcelas |
| `factorization_inconclusive` | Falta de certificado de sinal ou esgotamento dos deslocamentos |
| `analytic_premise_unproved` | Hipótese matemática em aberto |
| `computational_error` | Erro de execução, sem conclusão matemática |

O produtor de setor emite o diagnóstico de erro e encerra com falha
se não puder certificar a saída. O reprodutor rejeita divergências
mesmo quando o sinal seria o mesmo. O manifesto e a comparação
aritmética permitem auditar o cálculo. A validade dos argumentos
analíticos exige também a leitura das demonstrações.
