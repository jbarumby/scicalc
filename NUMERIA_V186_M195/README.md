# NUMERIA V186 M195 · Positividade física até 1,69

A forma física S37 tem piso positivo em ambas as paridades, com a
cauda infinita inteira. As duas montagens dão os seguintes limites
inferiores por unidade de norma quadrada.

| Semilargura | Piso par | Piso ímpar | Cabeça por paridade | Ordem reduzida | Potências primas |
|---|---:|---:|---:|---:|---:|
| $42/25$ | [$2^{-484}$](certificates/168-0.json) | [$2^{-472}$](certificates/168-1.json) | 256 | 1344 | 15 |
| $169/100$ | [$2^{-536}$](certificates/expanded-0.json) | [$2^{-472}$](certificates/expanded-1.json) | 256 | 1472 | 16 |

Por inclusão, cada piso vale em toda semilargura menor. A
[extensão local](RESOLVENT.md) dá ainda $2^{-537}$ nas duas paridades
até $169/100+2^{-552}$. A [M194](../NUMERIA_V186_M194) chegava a
$33/20+2^{-587}$. Em 1,69 o deslocamento de 29 já atua, com peso
$\log(29)/\sqrt{29}$ em cada sentido. O contato de 31 está fora.

## Quatro conclusões de alcance distinto

* **Certificação matricial.** A [prova](PROOF.md) documenta a montagem
  e os pisos. [RESULTS.json](RESULTS.json) lista os seis setores
  calculados. [FAILURE_DIAGNOSTICS.json](FAILURE_DIAGNOSTICS.json)
  registra os dois minorantes que falharam em 1,69 com 1536 translações
  e 384 testes logarítmicos. Os vetores [par](certificates/169-0.json)
  e [ímpar](certificates/169-1.json) dão valor físico positivo com os
  modos mais altos fixados em zero. A prova acoplada usa 2048 e 512
  testes em 1,69. O primeiro pivô inconclusivo no par ampliado foi
  resolvido por nova fatoração com deslocamento menor.
* **Extensão analítica.** [UNIFORM_EXTENSION](UNIFORM_EXTENSION.md)
  demonstra a implicação espectral proposta e a impossibilidade da
  hipótese forte como regra global com o passo original. A sequência
  real de larguras diverge. A cota ponderada para acompanhar a sequência
  continua aberta. [SAMPLING](SAMPLING.md) e
  [SAMPLING_REFINEMENT](SAMPLING_REFINEMENT.md) estudam sob RH uma
  modificação do passo, sem uso nos pisos finitos.
* **Aritmética global.** [ARITHMETIC_DEFICIT](ARITHMETIC_DEFICIT.md)
  prova novamente a identidade da taxa por Laplace e obtém um critério
  equivalente em centros primos. O cálculo de $A(13)$ dá aproximadamente
  0,132410036 em 172567 nós. A taxa subexponencial continua aberta.
* **Ponte histórica.** [S30_BRIDGE](S30_BRIDGE.md) analisa a transformação
  de base e produz uma comparação condicional com K400. A identificação
  densa e o custo das 2600 dimensões intermediárias não foram certificados.

[OPEN_PREMISES](OPEN_PREMISES.md) delimita as obrigações restantes.
Todos os indicadores globais continuam falsos. O [histórico](CHANGELOG.md)
liga a base e as execuções aos commits correspondentes.

## Reprodução

Na raiz desta pasta, com o restante do repositório ao lado ou com o
pacote de reprodução extraído, use Python 3.12 em Linux de 64 bits.

```bash
python3.12 -m venv ../venv-m195
source ../venv-m195/bin/activate
python -m pip install python-flint==0.9.0
sha256sum -c SHA256SUMS
python -O verify.py
./reproduce.sh --tests-only
./reproduce.sh --output ../m195-novo
```

Use um destino novo. A execução integral exige várias horas em série
e memória para matrizes Arb densas. Para distribuir entre máquinas,
rode uma vez por setor com a mesma versão de Python e python-flint.
O exemplo abaixo mostra os nomes e o procedimento de junção em série.

```bash
for s in 168-0 168-1 169-0 169-1 expanded-0 expanded-1
do
  ./reproduce.sh --sector "$s" --output ../m195-partes
done
./reproduce.sh --summarize --output ../m195-partes
```

O [workflow](../.github/workflows/numeria-m96-m128.yml) distribui as
seis tarefas, reúne os arquivos em `certificates/` e refaz os testes
em modo normal e `-O`. [analysis195.py](analysis195.py) reconstrói
a [evidência analítica](certificates/analysis.json), incluindo Binet,
as constantes de borda e de amostragem, o déficit e a ponte. No total,
seis setores, uma auditoria e dois relatórios devem coincidir byte a byte.
O produtor das matrizes recebe os parâmetros e calcula o resultado em
processo separado. A comparação com a referência ocorre no lançador.

`verify.py` verifica os hashes, as relações racionais e a agregação dos
registros existentes. Só a execução integral recalcula as matrizes.
Os campos `lo`, `hi` e `dyadic` usam pares $[m,e]$ com valor
$m\,2^e$. Os valores `display` facilitam a leitura. As provas de
análise funcional e os argumentos assintóticos são demonstrações
escritas, com auditoria computacional de constantes específicas.
