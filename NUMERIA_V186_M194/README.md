# NUMERIA V186 M194 · Extensão da forma S37 através de 27

**A forma física é positiva nas duas paridades para toda semilargura
$0<a\le1{,}65$.** A montagem inclui toda a cauda infinita. Uma
extensão analítica local dá ainda piso comum $2^{-485}$ até
$a=33/20+2^{-587}$. A questão das janelas arbitrariamente grandes
permanece aberta.

| Semilargura da montagem | Piso par | Piso ímpar | Piso comum | Potências primas |
|---|---:|---:|---:|---:|
| $81/50$ | [$2^{-448}$](162-0.json) | [$2^{-436}$](162-1.json) | $2^{-448}$ | 14 |
| $33/20$ | [$2^{-484}$](wide-0.json) | [$2^{-472}$](wide-1.json) | $2^{-484}$ | 15 |

O domínio é o da forma logarítmica em $[-a,a]$ com extensão por
zero. Os pisos valem em todas as semilarguras menores por inclusão.
O termo $27=3^3$ entra acima de $\log(27)/2\simeq1{,}6479184330$.
Na igualdade o contato tem medida nula. Em $1{,}65$ o peso é
$\log3/\sqrt{27}$ uma vez por sentido, inclusive nas linhas
cruzadas e nos Grams espaciais.

A [prova](PROOF.md) especifica a montagem, a estimativa do resto
de Binet por 66 primitivas, a absorção das bandas e a verificação
da matriz por resíduo de Gram. Os [resultados](RESULTS.json) trazem
os hashes e os limites diádicos. A aritmética parte da
[M193](../NUMERIA_V186_M193) no commit
[8a63851](https://github.com/jbarumby/scicalc/commit/8a638519100e763f702c88378b430271f59c7ea6).
A [execução de geração](https://github.com/jbarumby/scicalc/actions/runs/52458031506)
recalculou os oito setores. O trabalho de auditoria na integração
contínua exige uma nova execução aritmética e igualdade byte a byte.

## Efeito dos espaços de teste em 1,65

Em todas as tentativas a cabeça tem 256 índices por paridade e
a faixa baixa vai de 256 a 1087. O índice 0 é o primeiro em cada
paridade. A tabela dá o **primeiro índice coberto** pelo certificado
de cada tentativa, incluindo todos os índices seguintes até infinito.

| Testes logarítmicos | Translações | Início par | Início ímpar | Quocientes negativos nos minorantes, par e ímpar |
|---:|---:|---:|---:|---|
| 160 | 1088 | [17](165-0.json) | [19](165-1.json) | −2,463e−41 e −3,690e−32 |
| 320 | 1088 | [16](lift-0.json) | [18](lift-1.json) | −5,685e−45 e −5,165e−35 |
| 384 | 1536 | [0](wide-0.json) | [0](wide-1.json) | Matriz inteira positiva em ambas |

Os quocientes são aproximações de intervalos certificados em vetores
diferentes. Os dois [vetores iniciais](LOGLOSS.md) representam
polinômios de valor físico positivo, como confirma [logloss.json](logloss.json).
Essa análise não alimenta a matriz final. Um ensaio local exploratório
com 288 testes logarítmicos e 1536 translações excedeu 8 GiB e foi
interrompido sem resultado. Ele não integra as oito saídas certificadas.

## Extensão analítica

* [SYMBOL](SYMBOL.md) identifica a contribuição das frequências de baixa
  energia na junção de intervalos. O §6 dá uma condição suficiente
  para passos que alcancem toda largura finita. Falta controlar o
  resolvente projetado uniformemente à medida que a janela cresce.
* [SEMIGROUP](SEMIGROUP.md) prova um passo local por regularização
  do semigrupo e absorção do cruzado. O incremento de $2^{-587}$
  na semilargura usa a premissa bilateral de $2^{-484}$ em $1{,}65$.
* [EXTENSION](EXTENSION.md) reduz o problema global a uma taxa de
  crescimento de déficits aritméticos unilaterais. Demonstrar taxa
  nula seria equivalente a RH. O controle até $T=10$ envolve
  11201 nós e não determina essa taxa. Separadamente, 20598 painéis
  certificam piso maior que $1/64$ para $1{,}61\le a\le6$
  **somente no espaço de dois retângulos** ali definido.
* [TAYLOR](TAYLOR.md) remove a restrição de contorno único de S44
  para momentos em qualquer largura finita. Os 45 momentos testados
  nas semilarguras 1,62, 1,65, 3, 10 e 100 concordam com a segunda
  via de Hurwitz. Os [controles](analysis.json) distinguem o cálculo
  de momentos de uma certificação da forma completa.

A ponte S30 e as obrigações da cabeça histórica de 1050 modos
continuam distintas da conclusão física. Permanecem em `false` os indicadores
`S30_bridge`, `full_1050`, `L2_certified`, `L3_certified` e
`RH_certified`. Não se pressupõe RH.

## Reprodução integral

Use Python 3.12 com python-flint 0.9.0 no diretório M194, preservando
a árvore histórica autenticada do repositório. Escolha uma pasta
nova. Para os maiores setores recomenda-se um executor com pelo menos
16 GiB de RAM, com um processo de montagem por vez.

```sh
python3.12 -m pip install python-flint==0.9.0
sha256sum -c SHA256SUMS
python3.12 -O verify194.py
python3.12 replay194.py --tests-only
python3.12 replay194.py --output ../reproduzido-m194 --compare
```

O verificador racional e os testes rápidos não substituem o último
comando. O lançador autentica a cadeia histórica, prepara os insumos
em diretório temporário e chama os produtores em processos separados.
Para execução distribuída, substitua o último comando pelas duas etapas
abaixo. O fluxo de [GitHub Actions](../.github/workflows/numeria-m96-m128.yml)
executa os oito setores em paralelo e reúne seus arquivos antes da
auditoria, que também depende da M193.

```sh
for caso in 162-0 162-1 165-0 165-1 lift-0 lift-1 wide-0 wide-1
do
  python3.12 replay194.py --sector "$caso" --output ../setores-m194 --compare || exit 1
done
python3.12 replay194.py --summarize --output ../setores-m194 --compare
```

A montagem de cada setor começa pelos momentos e contatos, sem ler
os fatores publicados. A análise de perdas usa as duas testemunhas
regeneradas do primeiro ensaio. A comparação cobre os oito setores,
`analysis.json`, `logloss.json` e `RESULTS.json`. Os testes em Python
normal e com `-O` exercitam sinais, contatos ausentes ou repetidos,
adulterações de intervalos, lacunas, reservas e promoção indevida de
resultados restritos.
