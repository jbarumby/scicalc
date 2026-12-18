# Controle independente das correções atribuídas à V186S36

A descrição recebida atribui à S36 três correções. São a separação
das paridades, a aplicação dos pesos de quadratura e a retirada da
certificação de negatividade da S35. A consulta ao GitHub encontrou
280 cabeças de branches, 127 cabeças de PRs e nenhum nome de
referência para S35 ou S36. As buscas de commits por S35 e S36, de
PRs por S36 e de artefatos pelos nomes exatos
`NUMERIA_V186S35` e `NUMERIA_V186S36` retornaram zero. O caminho
`NUMERIA_V186S36/README.md` na branch padrão retornou 404.
O PR 127 estava sem comentários. Não se encontrou um pacote S35 ou
S36 nos diretórios centrais dos 52 ZIPs acessíveis em
`/workspace/attachments` e em `/workspace/shared/downloads`,
nem no índice local de arquivos. A busca foi limitada às
fontes acessíveis. Para cotejar as matrizes e o testemunho originais
são necessários o ZIP ou o commit e seus manifestos, além do vetor e
da identidade de operador à qual se aplica. [Repositório](https://github.com/jbarumby/scicalc) · [PR 127](https://github.com/jbarumby/scicalc/pull/127)

## Controle de montagem realizado

O código usa a largura exata da S32 e a banda teste
de multiplicador par não negativo com valor um em
\(1\le |t|\le2\) e zero fora dela. Escreva a transformada
de cada modo de Legendre ortonormal no semieixo com o fator de
Parseval da S32. Para \(t>0\) ela tem fase \(i^n\) e
amplitude \(\sqrt{2a(2n+1)/\pi}\, j_n(at)\). No semieixo
negativo, a contribuição de cada modo adquire o fator \((-1)^n\).
A soma dos dois semieixos cancela os cruzamentos de paridades
diferentes ponto a ponto. A matriz de amostragem, em cada
paridade, consiste em produtos exteriores com pesos positivos
\(h w_i\), onde \(h\) é a semilargura do painel e \(w_i\)
é o peso no painel padrão. Logo os pesos devem ser aplicados aos
produtos inteiros ou por \(\sqrt{h w_i}\) em ambos os vetores.
Um fator positivo uniforme no painel apenas reescala a sua
matriz. Omitir o jacobiano em entradas selecionadas altera a
matriz e pode inverter o sinal de uma forma quadrática.

Os dois controles executados são independentes. No primeiro,
o termo misto tem recinto [0,0] em GL3 para os modos 0 e 1.
Forçar um cruzamento real e duplicá-lo produz um valor negativo
para o vetor \((e_0-e_1)/\sqrt2\). No segundo, os modos 0 e 2
estão ambos no setor par. Omitir o fator \(h=1/2\) apenas no
elemento fora da diagonal produz um valor negativo para o vetor
\((e_0+e_2)/\sqrt2\). A quadratura usa pesos
[5/18, 4/9, 5/18] e os momentos de graus 0 a 5 foram checados
em racionais no painel padrão. O mapa afim transporta essa
identidade para o painel físico. A integração contínua é
envolvida diretamente por 512 células de Arb, separadamente
das avaliações nos nós, sem pressupor erro pequeno da GL3.

| Controle | Integral correta, recinto reduzido para exibição | GL3 correta, aproximação do recinto | GL3 alterada, aproximação do recinto |
| --- | --- | ---: | ---: |
| Mistura de paridades | [0,31099; 0,31473] | 0,31286064 | −0,13573956 |
| Jacobiano no cruzado par | [0,06782; 0,07002] | 0,06889956 | −0,07221335 |

Os recintos diádicos exatos estão nos JSONs. As saídas normais e
com `-O` coincidem byte a byte em ambas as precisões. Estes
controles reproduzem mecanismos de falso sinal descritos na
solicitação em uma forma auxiliar de banda finita. A forma
de Weil tem seu próprio símbolo assinado e seus próprios
termos físicos. Uma negatividade nela exige um vetor ligado
ao operador exato e um limite superior estritamente negativo
após todo o erro de integração e montagem. Os recintos acima
deixam esse teste histórico em aberto. [Arb 192 bits](results/PARITY_WEIGHT_CONTROL.json) · [Arb 256 bits](results/PARITY_WEIGHT_CONTROL_256.json)

Para repetir a partir da raiz do pacote, execute o script
`parity_weight_control.py` deste diretório com
`NUMERIA_V186S32/evidence/SPATIAL.json` como argumento.
A opção `--bits 256` muda a precisão, mantendo o mesmo painel,
os mesmos modos e as mesmas inclusões.
