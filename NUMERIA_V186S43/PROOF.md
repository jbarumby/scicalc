# Estrutura angular e acoplamento do complemento físico

O corte por paridade é \(N=1050\). Denote por \(E_h\) os primeiros \(h\) modos ortonormais da paridade e por \(Q\) o complemento dos primeiros \(N\). Cada certificado de piloto é para \(E_h\oplus Q\). As direções de índices \(h\) até \(N-1\) continuam pendentes. Usamos os pesos, a largura racional e a forma física da S37. A avaliação dos termos no lado aritmético da fórmula explícita independe de RH.

## Domínio e configuração do Schur

A representação da S37 é a compressão do multiplicador arquimediano real na transformação Fourier–Legendre, mais as translações truncadas com coeficientes reais e o polo separável por paridade. A forma do multiplicador semilimitado é fechada em seu domínio natural dado pela integrabilidade de \(\log(2+|t|)|Kf(t)|^2\). As translações e o polo são operadores limitados no intervalo físico. A restrição da forma ao subespaço fechado \(Q\) é densamente definida pelos modos polinomiais, e o teorema de representação das formas fechadas define \(T\). Para cada vetor de \(E_h\), a transformada é \(O((1+|t|)^{-1})\) por integração por partes no intervalo. Assim a ação arquimediana em vetores de \(E_h\) está em \(L^2\), e \(C\colon E_h\to Q\) é um operador de colunas. O Schur físico é \(S=H-C^*T^{-1}C\) porque a cota dirigida de \(T\) é estritamente positiva. A congruência da eliminação é limitada e preserva o domínio de forma.

## Três bandas com a mesma largura e o mesmo corte

A S37 fornece, para um \(d>0\) dirigido por paridade, o minorante de \(T\) dado por \(dI+K_Q^*(b(t)-b(1338))_+K_Q\), onde \(b\) é a envoltória inferior crescente de Binet a partir de \(1338\). Ponha \(v_1\le b(1800)-b(1338)\) e \(v\le b(2500)-b(1338)\), com \(0<v_1<v\) certificados. O multiplicador adicional domina
\[
v_1\,1_{[1800,\infty)}(|t|)+(v-v_1)\,1_{[2500,\infty)}(|t|).
\]
Separe \(Q=Q_1+Q_2+Q_3\) nos primeiros 512 modos, nos 512 seguintes e no complemento. Em cada degrau escreva \(f=f_a+f_b\) na separação \(Q_1\mid(Q_2+Q_3)\) ou \((Q_1+Q_2)\mid Q_3\). As estimativas de concentração V85 dirigidas fornecem \(\|1_{|t|<s_i}K f_b\|^2\le g_i\|f_b\|^2\). Por Young, com \(\theta=1/64\), e pela isometria de Fourier,
\[
\|1_{|t|\ge s_i}K f\|^2\ge
-\theta\|f_a\|^2+\bigl(1-(1+1/\theta)g_i\bigr)\|f_b\|^2 .
\]
Em \(Q_1\) a cota \(d_a\) da S42 é preservada. Em \(Q_2\) a melhora em relação à mesma cota é pelo menos \(v_1(1+\theta-(1+1/\theta)g_1)>0\), antes do arredondamento dos pisos. Em \(Q_3\) vale a cota \(d_b\) da S42 porque \(g_1\le g_2\), verificado com arredondamento dirigido. Os três coeficientes \(d_a,d_m,d_b\) são positivos. A ordem inversa fornece \(T^{-1}\preceq d_a^{-1}Q_1+d_m^{-1}Q_2+d_b^{-1}Q_3\). A implicação segue também da caracterização variacional de \(\langle y,T^{-1}y\rangle\).

## Preservação de sinais e cômputo dos Grams

Escreva \(C=C_0+E\) com \(C_0\) a diferença entre o núcleo logarítmico \(L\) e as translações \(A\). O termo \(E\) é o resto de digama e o cruzado do polo. Os termos \(t^{-2j}\) removidos da digama têm acoplamento nulo entre cabeça e cauda porque a primitiva com anulamento na fronteira de ordem \(2j\) de um modo da cauda tem projeção em graus a partir de \(n_0-2j\), conforme a prova do defeito. O teste de separação no código usa a maior ordem e os graus efetivos. Para a cauda capturada, forme os Grams \(G_i=C_0^*Q_iC_0\) com os sinais antes do produto. Na banda \(Q_3\) a cota é
\[
U_3=(1+y)A^*Q_3 A+(1+1/y)\overline L_3,\qquad y=1/64,
\]
onde \(\overline L_3\) é o majorante angular de Hankel certificado da S41. Aritmeticamente \(A^*Q_3A\) é a diferença exata entre o Gram de \(A\) completo e o Gram das linhas até a borda de \(Q_3\). Os erros de polos e digama entram uma vez em \((1+1/\nu)\|E\|^2/d_a\), com \(\nu=1/256\). Aplicando Young à inversa majorada,
\[
\overline G=(1+\nu)\left(\frac{G_1}{d_a}+\frac{G_2}{d_m}+\frac{U_3}{d_b}\right)
             +(1+1/\nu)\frac{\|E\|^2}{d_a}I
\succeq C^*T^{-1}C.
\]
A diferença entre os débitos antigo e novo é exatamente \((1+\nu)(1/d_a-1/d_m)G_2\succeq0\) com os demais parâmetros fixos. Um elemento diagonal do ganho tem limite inferior estritamente positivo em ambas as paridades. O certificado mantém o orçamento anterior para o termo de \(t^{-4}\).

A convolução inteira S42 fornece os coeficientes exatos de cada núcleo de contato \(R_{mn}\). Na integral arquimediana de contato, a substituição \(y=2s\) permite compartilhar os momentos \(\mu_j=2\int_0^1 s^j e^{as}/\mathrm{sinc}(2ias)\,ds\) entre as entradas. O código usa integração complexa de Arb, com o denominador inteiro e retorno não finito se um recinto de avaliação atravessar um zero. Os coeficientes transmitidos às translações preservam os sinais e a normalização. Em cada peça do intervalo físico delimitada pelos pontos de contato, \(A e_m\) é um polinômio de grau no máximo \(m\). O produto tem grau no máximo \(2\max m\), de modo que Gauss–Legendre de ordem \(\max m+1\) é exata para a peça. Os nós, pesos, pontos de contato e coeficientes são recintos Arb. A quadratura polinomial se aplica apenas aos Grams espaciais. Os testes de implementação comparam amostras com as primitivas polinomiais e com as integrais independentes da S42.

## Deslocamento e complemento de Schur recursivo

Para testar o deslocamento \(\sigma>0\), particione \(H-\overline G-\sigma I\) em blocos de 16. Se \(A=LL^*\succ0\) é o primeiro bloco, o próximo recinto contém \(D-Y^*Y\) com \(LY=B\). Os recintos de \(L\) e \(Y\) resultam de raízes e substituições dirigidas, e cada pivô precisa permanecer estritamente positivo. A indução por congruência implica \(S\succeq\sigma I\). O piso resulta do deslocamento validado. Se \(g\) é uma cota superior de \(\|\overline G\|\), vale \(\|T^{-1}C\|\le\sqrt{g/d_a}\), pois \(T^{-2}\preceq T^{-1}/d_a\). O menor valor da forma física no espaço do piloto é, portanto, pelo menos
\[
\frac{\min(\sigma,d_a)}{(1+\sqrt{g/d_a})^2}.
\]
O certificado exporta ambos os pisos e os extremos diádicos auditáveis. Uma falha da fatoração de \(H-\overline G-\sigma I\) é inconclusiva sobre \(S\).

## Controle da perda intervalar

O primeiro teste de 64 modos empregou o limiar histórico de raio da primitiva de Legendre. A fatoração recursiva deixou de provar positividade no prefixo 53 nas duas paridades. Vetores diádicos propostos nesse prefixo tiveram quocientes rigorosamente positivos de \(H-\overline G\) de aproximadamente \(1{,}23526\times10^{-61}\) e \(9{,}67211\times10^{-59}\). Alterar pesos de Young sem estreitar as primitivas deixou a conclusão em aberto. O segundo teste exige raio inferior a \(2^{-768}\) em toda a recorrência de primitivas, sobe a precisão interna até 8192 bits quando necessário e mantém a montagem global em 1536 bits.

Como rota adicional, se \(X\) é triangular diádica inversível e \(X^*(H-\overline G)X\succeq\delta I\) é validado por Gershgorin dirigido, então
\[
H-\overline G\succeq\frac{\delta}{\|X\|^2}I.
\]
O verificador usa uma soma de linhas de \(X^*X\) para o denominador e arredonda o quociente para um piso diádico. Os testemunhos são derivados por midpoint e avaliados com o recinto completo. [Diagnóstico inicial](INITIAL_64_DIAGNOSTIC.json) · [Expansão refinada](BLOCK_SCHUR.json)

## Direções críticas e limites da interpretação

A base polinomial tem métrica identidade. A triangular diádica proposta a partir do midpoint dá, depois do teste Arb, uma congruência com Gershgorin positivo. Seus últimos vetores são testemunhos verificáveis. Para cada vetor, o quociente físico de Schur está entre os quocientes de \(H-\overline G\) e \(H\). A decomposição exporta os termos arquimediano, primo e polo com sinais, a razão entre débito e cabeça e a massa espacial na metade central. Essa massa descreve os vetores certificados.

Os resultados geométricos da S30 seguem uma rota separada. Os complementos, Gram, projeções e débitos necessários à transferência são descritos no [relatório histórico](HISTORICAL_PROOF.md). O cálculo da correção angular de posto um, os domínios das potências, o sinal da digama e o posto para potências superiores estão em [defeito de compressão](DEFECT_PROOF.md). O termo de fronteira de posto dois, o interior do deslocamento de Casimir, o Gram de translações e os controles de Racah estão em [acoplamento aritmético](ARITHMETIC_PROOF.md).
