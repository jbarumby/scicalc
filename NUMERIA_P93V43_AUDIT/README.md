# P93-V.43 — Adendo à auditoria P93-V.40/V.42

Base imutável V.40: `8f236aca48db209badebb60269602994884ad714`. Este adendo preserva todos os arquivos e manifestos históricos. Não é novo cálculo local de Arb.

## B1: replays pesados
A auditoria externa atingiu limite de dez minutos. A execução GitHub Actions [46191608568](https://github.com/jbarumby/scicalc/actions/runs/46191608568), nesse commit, contém dois jobs bem-sucedidos que imprimiram explicitamente `Verified NUMERIA_P93V40/prefix_unshifted_400.json` e `Verified NUMERIA_P93V40/edge_directional_progression_600.json`. Os extratos de log e seus links de origem estão neste diretório. Isso confirma a igualdade integral dos objetos JSON pelos verificadores históricos, não uma nova reprodução independente em outro ambiente. A expressão “byte a byte” não é necessária para a comparação de objetos JSON do verificador de progressão.

A execução [46100274217](https://github.com/jbarumby/scicalc/actions/runs/46100274217) da V.42 (commit d4bcca56fb5fcdd8dd91857eb861cd39feadfed3) registrou ambos os setores certificados em 400 e 600, com 768 bits; os testes sintéticos normal e otimizado passaram. Artefato GitHub 15246723306 contém os resultados; os extratos aqui documentam a saída dos logs, não substituem a inspeção integral do ZIP.

Distinção importante: a progressão V.40 arquivada usa 512 bits e GL120 (345 painéis), enquanto a montagem anterior de 400 sem deslocamento e a V.42 usam 768 bits. Os pisos 0,0197026/0,0197157 (junção 200→400) e 0,0207707/0,0207729 (400→600) são pisos do complemento de Schur nos modos acrescentados, NÃO pisos da cabeça inteira. O corte infinito continua 3309, T=4500, localização=600. Permanecem 2709 modos por paridade e seu acoplamento. Não há certificado de cruzamento de 16 no espaço inteiro nem prova de RH.

## B2: documentação da almofada
O gerador histórico V.38 symbol38.py aplica, além da subtração de 10^-6 ao piso L, a fórmula `d = max(0, ceil(b - floor*1e6 + 1e-4))`, com b=10^6 beta. O déficit utilizado é d/10^6. A almofada adicional de 10^-4 na unidade micro equivale a 10^-10 na unidade física do símbolo antes do teto. A direção é conservadora (não diminui o déficit). Nenhum CSV ou valor histórico foi alterado. O replay espectral Arb continua sendo a verificação rigorosa das bandas de déficit.

## Reprodução de longa duração
O workflow de auditoria adicional executa os dois replays pesados em jobs separados, preserva stdout/stderr e registra o commit, versões e hashes. Não confunde falha de execução com negatividade matemática.
