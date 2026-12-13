# Inclusão dirigida dos seis painéis omitidos

A V182 omite analiticamente os painéis 0–92, 96 e 97 e, por cota localizada, os painéis 103–108. O painel 109 está montado. A V186-D relata replay aritmético de 36 grupos omitidos e seis grupos de controle do painel 109, a partir dos recibos V140/V141. A V186-E relata recálculo independente dos blocos assinados dos seis painéis em 864 nós GL144, usando Bessel cilíndrica em Arb e produtos GMP com o fator histórico. As duas etapas respondem a verificações diferentes. O replay das somas dos recibos confere os valores declarados nesses recibos. O recálculo matricial fornece um recinto direto para os blocos omitidos sob o vínculo do integrando. [V186-D](../NUMERIA_P93V186D/README.md) · [V186-E](../NUMERIA_P93V186E/README.md)

## Vínculo de identidade e teste de inclusão

Para cada paridade, sejam $C_X$ e $D_X$ as somas dos seis painéis ausentes, já com $C_X=R^*B_X$. O operador de omissão discreta é

$$
\Delta_X=\begin{pmatrix}0&C_X\\C_X^*&D_X\end{pmatrix}.
$$

A operação de conferir o recinto de $\Delta_X$ exige a identidade da largura, dos 12 momentos e sua Gram, dos 600 modos removidos, das 50 colunas novas, da paridade e fase, da malha GL144 e dos índices reais dos nós, da banda 1, do coeficiente $\beta_1$ e do fator $R$ exato. Exige também que os seis painéis estejam ausentes do acumulado montado. Autentique os dados pelo manifesto e pelos hashes esperados. Compare as listas de painéis e os nós efetivamente cobertos, pois um registro pode representar o par refletido de cada nó positivo. Some limites inferiores e superiores separadamente e aplique a transformação por $R^*$ na mesma escala. Para uma coluna do cruzado, a menor imagem de um produto linear sobre a caixa independente vem da escolha dos menores extremos dos produtos assinados. Só então se arredonda para fora. [Identidade da extensão](OPERATOR_IDENTITY.md) · [V142](../NUMERIA_P93V142/README.md)

Para conferir também os recibos históricos, para cada nó e paridade obtenha independentemente cotas para $|\omega_i(s_i-\beta_1)|$, $\|R^*a_i\|$ e $\|v_i\|$. Cada cota pode ser arredondada para cima na malha $2^{-768}$ e comparada com o inteiro de mesmo índice no recibo V140/V141. Se o recibo tiver somente uma soma de grupo, verifique a respectiva soma e conserve esse escopo. Com tetos inteiros $c_i,r_i,z_i$ e $S=2^{768}$, a contribuição aos limites misto e novo é $c_i r_i z_i/S^3$ e $c_i z_i^2/S^3$. Falha de uma comparação por excesso de raio exige melhorar o recinto ou classificar o teste como inconclusivo. Os recibos de norma permitem esse teste mesmo quando omitem os elementos assinados individuais.

Se houver dois recintos matriciais completos que aleguem o mesmo operador, uma inclusão elemento a elemento pode conferir que todo recinto independente cabe no histórico. Uma simples interseção de recintos verifica compatibilidade. Ela pode ser usada para apertar um recinto quando ambas as fontes já encerram, com prova, a mesma entrada exata. Recibos de norma e recintos matriciais têm saídas diferentes e devem ser identificados no relatório.

## Teste de Loewner reduzido a dimensão 50

Para um racional $\rho>0$, o complemento de Schur do bloco superior $\rho I_{612}$ dá as equivalências exatas

$$
\begin{aligned}
\Delta_X\succeq-\rho I
&\iff \rho^2 I_{50}+\rho D_X-C_X^*C_X\succeq0,\\
\Delta_X\preceq \rho I
&\iff \rho^2 I_{50}-\rho D_X-C_X^*C_X\succeq0.
\end{aligned}
$$

Para minorar a forma basta a primeira desigualdade, que preserva o sinal de $D_X$. Para certificar uma cota de norma são necessárias as duas. Uma rota dirigida verifica a positividade de cada matriz de ordem 50 por Cholesky, LDL ou uma congruência recertificada. Um teste inconclusivo nessa cota suficiente é distinto de um contraexemplo ao piso físico. Em aritmética exata de um ponto, as equivalências também permitem otimizar a cota racional por bisseção. Com intervalos e incerteza nos dados, registre o maior teste efetivamente verificado e o estado de cada tentativa.

Na malha $S=2^{768}$, sejam $A$ a matriz de somas dos extremos de $C_X$ e $W$ a matriz de diferenças. Assim, o centro exato é $A/(2S)$ e o raio é $W/(2S)$. A matriz de Gram tem centro inteiro $A^*A$ e erro por entrada no máximo

$$
|A|^*W+W^*|A|+W^*W
$$

na escala $4S^2$. Para centros dobrados $B$ e larguras $Z$ de $D_X$ e $\rho=p/q>0$, multiplique as matrizes do teste por $4S^2q^2$. Seus centros passam a

$$
4S^2p^2 I\ \pm\ 2Spq B\ -\ q^2 A^*A.
$$

Os raios correspondentes vêm de $2Spq Z$ para a parcela nova e do erro da Gram multiplicado por $q^2$. A desigualdade é invariante por essa escala positiva. A aritmética inteira conserva os sinais e os centros que caem entre dois pontos da malha.

Uma forma direcional mais geral usa $X\succ0$ e $Y=Y^*$ e satisfaz

$$
\Delta_X\succeq-\operatorname{diag}(X,Y)
\iff D_X+Y-C_X^*X^{-1}C_X\succeq0.
$$

Para $X=\zeta I$ e tetos $b\ge\|C_X\|$, $d\ge\|D_X\|$, obtém-se a escolha suficiente $Y=(d+b^2/\zeta)I$. O teto escalar bilateral da V186-D é a solução $\rho\ge d$ de $\rho(\rho-d)\ge b^2$. Se os intervalos assinados são conhecidos, a forma de ordem 50 usa a direção e o sinal dos blocos. Por exemplo, para $C_X=(3/5,0)^*$ e $D_X=1/5$, a escolha $\rho=3/5$ dá $3/25$ no teste inferior e $-3/25$ no superior. Portanto a cota necessária para minorar já vale nesse exemplo, enquanto a cota bilateral de mesmo valor falha. Esse exemplo é uma verificação algébrica, sem dados históricos.

A imagem de $\Delta_X$ está contida em $\operatorname{ran} C_X\oplus\mathbb R^{50}$. Seu posto é no máximo 100. Se $P$ projeta exatamente sobre $\operatorname{ran}C_X$, é possível aplicar Young apenas nesse suporte, obtendo

$$
\Delta_X\succeq\operatorname{diag}(-\zeta P,D_X-C_X^*C_X/\zeta).
$$

Para um projetor aproximado proposto por colunas diádicas $Y$ de posto verificado, defina $P=Y(Y^*Y)^{-1}Y^*$. Com $\epsilon,\zeta>0$, use $T=\zeta P+\epsilon(I-P)$. O débito no bloco novo é a soma de dois Grams separados, $C_X^*P C_X/\zeta+C_X^*(I-P)C_X/\epsilon$. Assim a componente fora do subespaço continua coberta mesmo com recintos largos. A execução V186-F usou $T=\rho A_{R'}$ na estratégia B. A variante de projetor é uma opção demonstrada para um orçamento direcional ulterior.

## Uso do débito e alcance das evidências

Há duas rotas para incorporar os seis painéis. A primeira mantém o acumulado parcial e aplica uma vez o débito diretamente verificado, escalar ou direcional. A segunda soma os recintos de $C_X,D_X$ ao acumulado e usa os raios resultantes no teste, recuperando o sinal dos painéis. Em ambas permanecem a cota das 95 omissões analíticas, a borda faltante, a ponte beta aplicável e o resto GL144 da regra completa já incluído na perda física histórica. A antiga reserva agregada de omissão é substituída pelas parcelas novas correspondentes. Qualquer redução de débito precisa de verificação com o mesmo $h\operatorname{diag}(R^*R,G)$ e o mesmo operador.

O relatório V186-E indica tetos espectrais diretos de aproximadamente $2{,}474765780710024\times10^{-9}$ e $1{,}720262542006615\times10^{-9}$. Essas aproximações resumem seus recintos, com valores inferiores aos limites publicados a partir dos recibos V186-D. O ZIP V186-E informado tem SHA-256 `62b74d00ee38d5be4abde3616c08614605a1249a2a90d14cbfaba5b914e9f86b` e o V186-D tem `72d0f66d5cc75a464e87f7cfc36098491f95f27767754554859132c81bff6b33`. A revisão pública atual permite conferir os relatos e o teste matemático. Os recintos e recibos originais desses dois ZIPs são necessários para uma nova execução de inclusão sobre seus valores. O painel 144 citado na V186-E é um recálculo independente de um painel montado e fica fora das seis omissões. [Relato dos recibos](../NUMERIA_P93V186D/README.md) · [Relato dos blocos diretos](../NUMERIA_P93V186E/README.md)

A V186-F executou a inclusão direta com o fator reconstruído $R'$ e os $B,D$ independentes. O teste bilateral de ordem 50 produziu cotas racionais $2474765780710023/10^{24}$ e $344052508401323/(2\,10^{23})$ para o débito dos seis painéis nas novas coordenadas. A estratégia C usou os próprios blocos e preservou o teto residual exato $2\,10^{-29}+10^{-11}+10^{-214}$. Os dois testes residuais físicos passaram nessas coordenadas, sujeitos às hipóteses de vínculo analítico. [Normas e Schur](alternate-certificate.json) · [Prova condicional](PROOF.md)
