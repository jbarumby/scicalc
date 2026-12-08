# NUMERIA P93 — auditoria de pré-requisitos V106–V112

**Status:** auditoria documental/matemática e validação de um precondicionador reutilizável para a cabeça 600+12; nenhum cálculo incremental 800+12 foi executado.

## 1. Evidência de referência conferida

- **V97, run 47713210317:** certificado histórico 600+12 nas duas paridades, com 768 bits e matrizes 612×612. O replay V108 usa o resultado final arquivado e certifica novamente o gate nas duas paridades. O hash do `prepared.json.gz` é `1f29c3325414be649e88c8eec36b45cab442a7b1a3124b9163827d99af1e4f82`; `joint.json.gz`: `79305a3f26ce86e22ea7debce0942b078908d32819b4b0d6a875dd914bdc9ec4`; `ordinary.json.gz`: `da0a3cb31df83652f385f457b1d1b87dab83211b2bd1ec206da152b01f011de5`.
- **V98A, run 47718640394:** o transporte/isometria geométrica até 800 está verificado nas duas paridades, hash `7dfd9ebe1b99c2d25959d05f86027393418db142021b6400e3d9d59c586dc6bb`; o artefato afirma `new_head_assembled: false`. Portanto, não é evidência de positividade da cabeça 800+12.
- **V108:** recertificação da cabeça arquivada 600+12 em Arb a 768 bits passou nas duas paridades, em Python normal e `python -O`. A envoltória arquivada contém a reconstrução de um único débito GL ordinário; o gate foi aplicado à envoltória arquivada, sem novo débito. Foram preservadas 374.544 posições por paridade e não houve remontagem de quadraturas.
- **Precondicionador V112:** foi gerado uma vez por paridade um `R` triangular superior exato dyádico de 612×612. Após a serialização compacta, a congruência `R* H R` foi novamente certificada em Arb a 768 bits nas duas paridades. O artefato contém pisos estritos positivos e vincula os hashes V97/V108; não contém ganho V112 real.
- **Árvores de trabalho:** os ramos locais de desenvolvimento V93 e os certificados históricos permaneceram intocados. Esta branch de auditoria, baseada em `main`, contém a derivação Woodbury/Schur, protótipo racional, sete testes e scripts de reprodução; o fator Arb de 42 MB é entregue separadamente.

## 2. Inventário remoto

Na inspeção dos refs de `jbarumby/scicalc`, os ramos P93 mais novos encontrados são V98A (`numeria-p93v98a-localization-transport`), V97 e V93. Não foram encontrados refs ou PRs V106, V107, V109, V110, V111 ou V112. Também não foi localizada evidência que feche os pré-requisitos V106/V107 indicados pelo anexo V108. Esta constatação é limitada aos refs e PRs acessíveis no momento da inspeção; não prova que não exista material fora do repositório ou em artefatos não publicados.

## 3. Identidade proposta para redução do débito excepcional

A identidade

\[
R_{600}-R_{800}=\eta^{-1}D(\Pi_{800}-\Pi_{600})D\succeq0
\]

é válida sob as seguintes hipóteses comuns num espaço de Hilbert: (i) um mesmo operador limitado e auto-adjunto `D`; (ii) o mesmo escalar `eta > 0` nos dois termos; (iii) `Pi_600` e `Pi_800` são projetores ortogonais sobre subespaços encaixados, com `ran(Pi_600) \subset ran(Pi_800)`; e (iv) `R_m := eta^{-1} D Pi_m D`. De fato, `Pi_800 - Pi_600` é um projetor ortogonal positivo e

\[
D(\Pi_{800}-\Pi_{600})D
= ((\Pi_{800}-\Pi_{600})D)^*((\Pi_{800}-\Pi_{600})D)\succeq0.
\]

A desigualdade preserva-se por congruência em qualquer matriz de coordenadas `F`: `F* (R_600-R_800) F \succeq 0`. A métrica transformada deve ser transportada pela mesma congruência; não se pode substituir por identidade sem demonstrar isometria.

**Resultado da auditoria:** a prova abstrata está fechada, mas a aplicabilidade ao objeto V93B não está certificada. O código arquivado constrói a contribuição excepcional por `direct + eta^{-1} completion`, usa uma Gram de momentos e sua fatoração/inversa intervalar, uma aproximação nodal do kernel e restos de interpolação. A função `stable_joint` recalcula as coordenadas `U0` dependentes de `m`, forma a conclusão de Schur e acrescenta erros `ed + eta^{-1} ec`. A equivalência exata desses objetos com um mesmo `D Pi_m D`, com projetores encaixados e um eta comum, não é provada pelos arquivos disponíveis. Os recintos para o valor final são certificados, mas isso não autoriza subtrair dois limites de normativos diferentes para afirmar uma melhora Loewner.

Para promover V110 a certificado, será necessário: definir o espaço e o operador excepcional exato antes da quadratura; provar que o resto de interpolação e a conclusão de Schur pertencem ao orçamento sem mudar `D` ou `eta`; identificar os projetores de 600 e 800 no mesmo espaço; provar o encaixe e o transporte métrico; e certificar os blocos/acoplamentos em Arb, incluindo os raios de arredondamento.

## 4. V111/V112 e montagem incremental

A cota direcional

\[
\Delta\succeq\eta^{-1}(K^*Y+Y^*K-Y^*GY)
\]

precisa de `G \succeq 0`, da identidade de completar quadrados que relaciona `G`, `K` e o termo de ganho, e de um `Y` dyádico fixado antes da avaliação. Nenhum arquivo V111 com esses contratos, propostas dyádicas, recintos Arb e resultados reprodutíveis foi localizado; não há como atestar as hipóteses ou computar os acoplamentos com segurança a partir do rótulo V111.

O scan adaptativo V112 de postos 4/8/12/24/48 também não foi executado: a seleção não pode depender de autovalores de midpoint, e não existem ainda os operadores/acoplamentos V109–V111 validados com os quais compararia os minorantes certificados. Seria necessário calcular e certificar os menores limites espectrais para ambas as paridades, com e sem redução excepcional, usando um método de recintos (por exemplo, congruência/Schur certificado), em vez de promover eigenvalues de midpoint a certificados.

Assim, os prefixos 650, 700, 750 e 800 permanecem bloqueados. V98A verifica apenas a geometria do transporte; faltam montagem da nova cabeça, positividade do Gram apropriado, transporte das contribuições localizadas e os gates conjuntos/Schur. Não se executaram novas quadraturas ou montagens para 800 modos, nem se alterou a largura ou a fonte; a única etapa matricial nova foi gerar/verificar uma vez o precondicionador 612×612 por paridade.

Para a matriz completa 812×812, os blocos densos novos correspondem a uma matriz cruzada retangular de 612×200 = 122.400 entradas e sua transposta (ou seja, 244.800 posições na matriz completa), mais o bloco novo 200×200 = 40.000; total: 284.800 posições densas novas por paridade. É uma contagem de planejamento, não um cálculo realizado. As 374.544 posições antigas por paridade são preservadas.

## 5. Próximos gates mínimos

1. Publicar e auditar as evidências V106/V107 e ligar hashes, convenções de coordenadas, Gram e positividade ao transporte V98A.
2. Auditar V109 contra os dados V97: reutilização das entradas antigas deve ser vinculada por hashes, e qualquer entrada incremental deve ter definição de quadratura, nós, pesos e erro próprios.
3. Provar a identidade de operador e projetores necessária a V110 para o operador excepcional real de V93B; conservar `eta` e debitar cada resto apenas uma vez.
4. Para V111, fixar `Y` racional/dyádico, provar os blocos `G,K` e produzir recintos Arb a até 768 bits nas duas paridades.
5. Só então realizar o scan V112 com minorantes certificados; escolher o menor posto que passe os gates, sem usar eigenvalues de midpoint como prova.
6. Apenas após os gates anteriores, montar incrementalmente 600/650/700/750/800, com uma aplicação do erro GL, métrica transportada, tolerância exterior fixa e gates de congruência conjunta e Schur residual nas duas paridades.

Não há novo certificado de 800+12, cruzamento de 23 ou RH global nesta auditoria.
