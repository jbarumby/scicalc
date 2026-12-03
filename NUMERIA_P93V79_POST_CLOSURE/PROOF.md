# Reserva espectral para a dilatação local

Seja \(a\) a meia-largura da V.78, \(r=1+h\) e \(U_r f(x)=r^{-1/2}f(x/r)\). Adote a transformada do projeto, com medida \(dt/(2\pi)\). Na forma exata puxada para \([-a,a]\), os símbolos são avaliados em \(t/r\). Até \(2ra<\log(19)\), a lista de potências primas é \(2,3,4,5,7,8,9,11,13,16,17\). O argumento da V.76 limita a perda conjunta do termo arquimediano e dos polos por \(28h\|f\|^2\). A soma das primeiras inclinações dos onze termos é menor que 23, como na V.77, de modo que a perda do símbolo de primos é no máximo \(23h|t|\), ou 24 onde essa cota é menor.

Considere a prova arquivada do minorante original. Entre \(T=4500\) e \(R_0=1{,}5\cdot10^6\), o replay da tabela valida \(\Psi_{10}-2+d\) em todas as células e lacunas, com pisos diádicos estritamente positivos. Essa folga pode ser retida antes de aplicar Young à parcela negativa \(d\). Entre \(R_0\) e \(\Omega=10^7\), retém-se a cota de Binet crescente de \(\Psi_{10}-2\), positiva já em \(R_0\). Acima de \(\Omega\), primeiro paga-se a parcela de alta frequência do deslocamento de 17. A V.77 absorve a perturbação adicional dos onze cossenos pela folga restante, usando concavidade até \(10^{18}\) e a reserva crescente após esse corte. Os três intervalos usam reservas distintas.

Sejam \(\ell_{\rm tab}\) o menor piso nas células listadas e lacunas e \(\ell_{\rm B}\) o piso de Binet em \(R_0\). Para

\[
0\le h\le \min\left(10^{-18},\frac{\ell_{\rm tab}}{23R_0},\frac{\ell_{\rm B}}{23\Omega}\right),
\]

a perda dos cossenos fica absorvida em toda a faixa \(|t|\ge T\). Abaixo de \(T\) ela custa no máximo \(23Th\). Logo \(\mathcal W_{ra}(U_r f)\ge \langle Mf,f\rangle-(23T+28)h\|f\|^2\), com \(K=103528\). A partir do piso \(m\) da V.75, escolha o menor entre a cota de \(h\) acima e \(m/(2K)\). As comparações racionais confirmam \(h=m/(2K)\) no caso observado, \(2ra<\log(19)\) e piso \(m/2\). O ganho na meia-largura é de aproximadamente \(7{,}10528\cdot10^{-86}\), fator superior a 2.221 sobre a via escalar da V.77.

## Custo direcional abaixo de 4.500

O novo corte também pode ser aplicado à parte positiva \(L_+\) da inclinação assinada. Para cada painel real \(J\) obtenha por Arb um recinto \(\ell\le L(t)\le u\) da soma assinada dos onze termos. Se \(u\le0\), a majorante é zero. Se \(\ell\ge0\), use \(L\). Se \(\ell<0<u\), a convexidade de \(x\mapsto[x]_+\) dá

\[
[L(t)]_+\le \frac{u}{u-\ell}\bigl(L(t)-\ell\bigr).
\]

A parcela constante pode ser integrada pela Gram de banda, e a parte proporcional a \(L\) é analítica no painel. A taxa de erro GL120 para a parte analítica usa novas envoltórias de Bernstein a \(\rho=4\). Para produto Fourier–Legendre dividido por \(\pi\), o limite é \(2a\exp(2a|\Im z|)/\pi\). Para \(L\), use \(|z|\,23\exp(|\Im z|\log17)\). Para o resto quadrático, use \(|z|^2\). Nos painéis até 16, \(|z|<17\), \(|\Im z|\le15/64\). Nos demais, \(|z|\le4524\), \(|\Im z|\le15\). O cálculo racional dá envoltórias \(10^4,10^{42}\) para a inclinação e \(10^3,10^{27}\) para a parte quadrática. O erro por entrada de cada painel com envoltória \(M_J\) fica abaixo de \((16/3)|J|M_J4^{-240}\), pela exatidão até grau 239 e pela massa positiva dos pesos. Multiplique o erro pelo módulo do coeficiente da corda ou do peso quadrático. Essa construção integra funções analíticas diferentes em cada painel. Ela não aplica quadratura diretamente à parte positiva.

Para as direções de menor margem, uma etapa verificável é restaurar a cabeça autenticada e propor um subespaço com um solucionador numérico. Verifique os blocos e seus acoplamentos em Arb, com os pisos do complemento. O débito direcional pode então usar o peso \(W\) do orçamento de Schur, na mesma ordem de Loewner da cabeça. A condição de Schur entre o subespaço e o complemento evita tomar a norma global de \(V\) na região de pequena margem. Nenhum espectro aproximado, vetor isolado ou resolução da parte positiva identifica sozinho esse subespaço. [Dedução e teste direcional](DIRECTIONAL.md)

## Pré-teste para cruzar 19

Na largura de teste logo acima de \(\log(19)/2\) e abaixo de \(\log(23)/2\), inclua 17 no novo símbolo regular \(\Psi_{11}\) e trate a translação de 19 como termo de borda. A aritmética dirigida confirma a absorção de Binet em \(\Omega=5\cdot10^7\) com \(\eta=8/15\), com folga superior a \(0{,}2829\). A expressão de Binet para o mesmo orçamento em \(10^7\) fica abaixo de zero. A cota de Binet sem o débito de borda já dá \(\Psi_{11}>2\) para \(|t|\ge6\cdot10^6\). Assim, basta cobrir com uma tabela nova a faixa que requer localização entre \(T\) e \(6\cdot10^6\), incluindo lacunas. Para uma célula, combine a expansão centrada dos cossenos com um limite dirigido do segundo termo e a monotonicidade arquimediana. Refine células com margem inconclusiva. Se a localização não deixar um piso positivo, ajuste os multiplicadores e controle os blocos cruzados antes da montagem.

Em \([0,T]\) o novo símbolo subtraído de 2 tem módulo menor que 20 por monotonicidade da parte real da digama e pelas amplitudes dos onze cossenos. Para testar o corte \(N=3450\) por paridade, aproxime \(e^{iatx}\) em \([-1,1]\) por Chebyshev até grau \(2N-1\). Com \(A=1{,}473\), \(\rho=5/4\), \(d=\rho-\rho^{-1}\), o quadrado da norma residual do funcional com normalização \(\sqrt a\) é limitado por

\[
\frac{8A e^{ATd}\,\rho^{-4N}}{(1-\rho^{-1})^2}.
\]

Com efeito, o erro uniforme de truncamento é limitado por \(2e^{ATd/2}\rho^{-2N}/(1-\rho^{-1})\), e o comprimento 2 do intervalo fornece o fator da norma quadrática. A cauda par ou ímpar fica contida no complemento de todos os polinômios de graus menores que \(2N\). Integrar a cota em \([-T,T]\) com medida \(dt/(2\pi)\) fornece uma cota de concentração inferior a \(10^{-34}\). Isso verifica uma parte do orçamento de cauda. As perdas de localização, os novos limites GL para o símbolo de onze termos e as duas cabeças numéricas permanecem por certificar. [Pré-teste dirigido](next_nineteen.py)
