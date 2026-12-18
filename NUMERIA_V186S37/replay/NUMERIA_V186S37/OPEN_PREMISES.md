# Premissas pendentes da V186S37

| Etapa | Evidência necessária | Situação nesta entrega |
| --- | --- | --- |
| Identificação física | Domínio, fórmula explícita, fases, metrificação, paridades e os treze termos primos com 23 uma vez. | Demonstrados na forma física. As sondas de H, C e T usam a mesma forma e a mesma largura. |
| S30 e L2 | Recintos físicos integrais da cabeça V97 e do cruzado na geometria histórica com Gram, $R$, bandas beta, termos de borda, polo e omissões. Relação de Loewner com a matriz usada pela S30, nos mesmos extremos e coordenadas. | A regra GL144, o envelope de quadratura e os sete coeficientes beta foram auditados. Os quatro membros NMRD1 do ZIP S27C foram autenticados. A aplicação linha a linha da regra nos blocos históricos e a ponte de operador permanecem abertas. |
| Geometrias S30 e S37 | Vínculo de $R$ e dos momentos com a cabeça histórica. Cotas reais para as 50 coordenadas Legendre novas que separam a parte puramente Legendre S30 do corte 1050. | A S30 separa 600 modos, 12 momentos e 400 modos adicionais. A S37 usa exclusivamente Legendre na cabeça. O corte exterior 3600 da S30 tem seu próprio orçamento. |
| S27B e S28 | Domínio e métrica de $B_{\rm hist}$, certificado de $4/25$, canais negativos e todos os débitos no mesmo operador. | Os originais seguem pendentes de autenticação. O operador $B$ físico alternativo é coercivo com a nova cota espacial. |
| S35 e S36 | ZIPs ou commits autenticados com matrizes, recintos, pesos efetivos e testemunho histórico de negatividade. | A busca nos refs e nos commits acessíveis ficou inconclusiva. Controles independentes de paridades e jacobiano passaram a 192 e 256 bits. |
| Cap V87 | Identidade da projeção dos momentos refinados e das cargas de cabeça na montagem histórica. | A V186S32 provou o cap $49/25$ para $Q_{\rm loc}$. Aplicá-lo a $Q_{1050}$ com a reserva $1/16$ está refutado. O teste físico local desta versão usa translações diretas. |
| Fechamento L3 no corte 1050 | Gram dirigido do acoplamento para as demais direções finitas, ou testemunho residual ponderado que cubra os 1050 modos e o mesmo $T$ infinito. | O Schur fecha para 5 modos de cabeça no par e 6 no ímpar, cada prefixo com toda a cauda. As 1045 e 1044 direções complementares da cabeça continuam em aberto. O próximo prefixo em cada paridade ficou inconclusivo. |
| RH | Demonstração global independente. | O resultado está restrito à forma e aos espaços indicados na janela histórica. |

A auditoria histórica contém os IDs, SHA-256 e os membros necessários
para os insumos V108, V97, J3600, S27C, S29 e V186-O. O ZIP
grande com as somas brutas S27C é entrada opcional do replay histórico
e tem seu hash fixado no código. O JSON portátil permite repetir as
verificações de quadratura e de coeficientes usando apenas este pacote.
O orçamento L2 deve contabilizar cada perda GL24, GL144 e de omissões
usando seu próprio suporte e uma vez. A prova física desta etapa já
contabiliza todos os termos da borda e dos polos em seus blocos
correspondentes de forma.

[Identidade histórica e referências dos insumos](HISTORY.md) ·
[Prova e método residual ponderado](PROOF.md)
