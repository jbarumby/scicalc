# Certificação de Schur na métrica física

Para uma paridade, seja \(A_R=R^*A_{97}R\) a cabeça arquivada após a congruência, \(C=R^*B\) o bloco cruzado e \(D_0\) a diagonal nova com sua contribuição escalar. Os cinquenta modos projetados sobre o complemento fixo têm Gram \(G=I-JJ^*\). A margem física \(h\) desloca a matriz por \(h\operatorname{diag}(R^*R,G)\). Se \(e_A\) e \(e_D\) são os débitos correspondentes nas coordenadas precondicionadas, os blocos deslocados são

\[
L=A_R-hR^*R-e_AI,\qquad T=D_0-hG-e_DI.
\]

A escolha dos débitos depende da versão dos blocos. Aplicar o teto de omissão depois de já incorporar os mesmos painéis paga a parcela duas vezes. A mesma ressalva vale para os erros históricos já incluídos em \(A_{97}\). [Identidade do operador](OPERATOR_IDENTITY.md)

## Teste residual com cabeça completa

Verifique \(L\succeq bI\), com \(b>0\), em Arb. Fixe uma proposta diádica retangular \(X\) e forme em recintos dirigidos \(Z=C-LX\). A identidade de completar quadrados fornece

\[
C^*L^{-1}C=X^*C+C^*X-X^*LX+Z^*L^{-1}Z.
\]

Majorando o último termo por \(Z^*Z/b\), basta verificar a positividade de

\[
T-X^*C-C^*X+X^*LX-Z^*Z/b.
\]

A expressão usa as entradas efetivas de \(L\) e \(T\). A proposta \(X\) pode ser obtida por uma resolução nos centros dos recintos. A verificação volta aos recintos completos e trabalha com a proposta exata. Uma congruência racional quadrada \(Q\) permite testar \(Q^*SQ\) para qualquer matriz simétrica \(S\) do teste. A própria positividade estrita desse produto implica que \(Q\) é invertível. O código inclui eliminação LDL dirigida e eliminação racional exata de uma matriz pontual como rota independente para exemplos de controle. O tamanho de um pivô de LDL não é por si só um piso espectral. Um pivô aberto encerra aquela tentativa. [Implementação](schur.py)

## Rota escalar com o acumulado V182

Na ausência do fator original, a relação \(A_{97}\succeq\alpha I\) implica \(R^*R\preceq A_R/\alpha\). Se o resumo histórico fornece \(A_R\succeq\gamma I\) para o mesmo \(R\), a cota

\[
L\succeq ((1-h/\alpha)\gamma-e_A)I
\]

reduz o teste a um Schur de ordem 50 com \(C^*C/((1-h/\alpha)\gamma-e_A)\). O bloco novo mantém \(hG\). O replay autentica o acumulado V182, o resumo V108 e o recinto V126 de \(J\). Calcula \(C^*C\) em Arb e por centros e raios inteiros FLINT. A busca diádica conserva apenas deslocamentos que passaram no teste dirigido. O ponto seguinte registra uma tentativa inconclusiva e a resolução da busca. [Replay](scalar_replay.py)

As duas versões usam o teto arquivado da V182 e os tetos espectrais publicados na V186-E com arredondamento racional para fora. O primeiro caso permite cotejar a V185-B no mesmo acumulado. O segundo é condicionado à validade dos tetos V186-E nas coordenadas históricas. A comparação com a V186-B/C conserva o método e a escala indicados em cada registro. O resumo da V186-C publica valores decimais dos seus deslocamentos e a V186-B publica as razões \(\theta\). O JSON usa o produto exato da razão publicada pelo piso diádico arquivado para essa referência, cujo arredondamento difere ligeiramente dos decimais publicados. [V185-B](../NUMERIA_P93V185B/V182_RECOMPUTATION.md) · [V186-B](../NUMERIA_P93V186B/README.md) · [V186-C](../NUMERIA_P93V186C/README.md) · [V186-E](../NUMERIA_P93V186E/README.md)

| Paridade | V185-B | Replay com reserva V182 | Replay com tetos V186-E | V186-B/C publicado |
|---|---:|---:|---:|---:|
| Par | \(3{,}696\,10^{-113}\) | \(3{,}783004907\,10^{-113}\) | \(3{,}783005026\,10^{-113}\) | \(7{,}714303183\,10^{-113}\) |
| Ímpar | \(1{,}1613\,10^{-108}\) | \(1{,}166577575\,10^{-108}\) | \(1{,}166577616\,10^{-108}\) | \(2{,}360177695\,10^{-108}\) |

Todos os números são margens físicas condicionais. O refinamento da busca escalar e o uso de \(G\) elevam o ponto testado da V185-B em aproximadamente 2,354% na paridade par e 0,4545% na ímpar com os tetos V186-E. A troca de reserva para os tetos V186-E na mesma busca eleva o piso físico em aproximadamente \(1{,}19335\,10^{-120}\) e \(4{,}03755\,10^{-116}\), respectivamente. Os valores permanecem próximos da metade das margens publicadas na rota com a cabeça completa da V186-B/C. Python normal e `-O` produziram os mesmos bytes. [Certificado com extremos exatos](scalar-replay.json)

## Teste efetivo com a cabeça inteira e coordenadas regeneradas

O `joint.json.gz` V97 foi autenticado e forneceu os recintos físicos completos de ordem 612. A proposta triangular $R'$ foi congelada na malha $2^{-800}$ e a congruência $R'^*H_0 R'$ foi verificada nos recintos. A matriz superior deslocada usa $R'^*R'$ completo. Os recintos brutos vieram dos dois checkpoints esféricos autenticados para os 248 painéis, combinados com a soma dos seis painéis omitidos. Os produtos $R'^*B$ foram feitos em inteiros FLINT dirigidos. O teste de ordem 50 com ambos os sinais recalculou os débitos exatos da estratégia A nas coordenadas novas, sem tomar os decimais publicados como entradas.

| Paridade | Deslocamento físico testado | Schur A uniforme | Schur B Young | Schur C direto |
| --- | ---: | ---: | ---: | ---: |
| Par | $7{,}7143109740580357\times10^{-113}$ | $2{,}388397974\times10^{-4}$ | $2{,}388421193\times10^{-4}$ | $2{,}395430034\times10^{-4}$ |
| Ímpar | $2{,}3601800791511813\times10^{-108}$ | $1{,}125915350\times10^{-5}$ | $1{,}126085801\times10^{-5}$ | $1{,}177339815\times10^{-5}$ |

Os valores da tabela são exibições arredondadas dos extremos exatos do JSON. O teste anterior com o débito V182 deu aproximadamente $2{,}36702\times10^{-4}$ e $8{,}78360\times10^{-6}$ nesses mesmos deslocamentos. Comparado com A, C elevou o piso suficiente de Schur em aproximadamente 0,294% no par e 4,57% no ímpar. Os deslocamentos físicos certificados condicionalmente excedem os números publicados na V186-C por cerca de uma parte por milhão. As três estratégias passaram nesse ponto. Essa observação mede o ganho no Schur com $h$ fixo. A diferença entre os melhores pisos físicos de cada estratégia requer uma busca separada em $h$.

As duas estratégias que incluem $D_o$ conservam seu sinal. A estratégia B aplicou $T=\rho R'^*H_0R'$ com $\rho$ igual ao teto recalculado da norma conjunta, usando o piso dirigido da cabeça para majorar a inversa de $T$. A estratégia C somou $C_o$ e $D_o$ e passou pela Cholesky intervalar da cabeça deslocada e pelo LDL intervalar do complemento residual. O certificado mantém as hipóteses de identidade analítica do operador. Os resultados usam as novas coordenadas e o acumulado bruto independente. [Dados e testemunhos determinísticos](alternate-certificate.json) · [Verificador](alternate_replay.py)

## Reprodução

```sh
python -m unittest NUMERIA_P93V186F.test_schur
python -O -m unittest NUMERIA_P93V186F.test_schur
python -m NUMERIA_P93V186F.scalar_replay \
  --v182 "$V182_ZIP" \
  --head-summary NUMERIA_P93V185B/v108-head-summary.json
```

Os quatro testes usam uma cabeça inteira construída sobre racionais, um contraexemplo para a substituição da métrica pela identidade e casos de recusa de um fator singular, uma proposta singular e um pivô intervalar aberto. O replay V182 usa 768 bits. A aplicação da prova residual à nova congruência do acumulado está documentada com seus próprios insumos. Os indicadores de liberação da cabeça e do cruzamento continuam sujeitos à auditoria das hipóteses analíticas. [Replay em coordenadas regeneradas](alternate_replay.py)
