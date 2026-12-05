# Base enriquecida e obstrução da cabeça para 23

O cálculo usa o CSV certificado da V.86 no SHA-256 registrado no JSON. Os blocos 68, 175 e 424 têm 18, 18 e 17 células. Por paridade, ponha $k_t(x)=\cos(tx)/\sqrt\pi$ ou $\sin(tx)/\sqrt\pi$, conforme o setor. Se $d_i$ é o peso da tabela no bloco $J_i$, o vetor escolhido é $w_i=\int_{J_i} d_i(t)k_t\,dt$. Ele tem a mesma direção de $E_i^*1$, onde $E_i$ é a transformada de paridade em $L^2(J_i,d_i(t)dt)$. Usar $w_i$ sem normalizar nesta etapa preserva o subespaço.

## Independência e termos cruzados externos

O produto interno bruto se calcula com o núcleo

$$
\langle k_t,k_s\rangle=\frac{\sin(a(t-s))}{\pi(t-s)}
+(-1)^p\frac{\sin(a(t+s))}{\pi(t+s)}.
$$

Para cada par de células, aplica-se a diferença dupla aos quatro extremos da primitiva $H(x)=x\operatorname{Si}(ax)+\cos(ax)/a$. A matriz projetada é $G_{ij}=\langle w_i,w_j\rangle-\langle P_Nw_i,P_Nw_j\rangle$. A GL3 nas células fornece vetores diádicos aproximados $q_i$ de $P_Nw_i$. Para uma célula de raio $r$ e massa $m$, o erro em norma é no máximo $2mr^6\sqrt{2a^{13}/(13\pi)}/6!$. Isso segue do limite Hilbert para a sexta derivada de $k_t$, da exatidão até grau cinco e da positividade dos pesos. À soma desses limites acrescenta-se o erro de arredondamento dos coeficientes. Se $\|P_Nw_i-q_i\|\le\epsilon_i$, o débito do produto interno é $\epsilon_i\|q_j\|+\epsilon_j\|q_i\|+\epsilon_i\epsilon_j$.

Com $N=3675$, os erros de projeção ficam abaixo de $4{,}870\times10^{-11}$. Todos os pivôs da Cholesky de $G$ ficam acima de $4{,}71$ nas duas paridades. A base acrescida é exatamente ortonormal ao aplicar $L^{-\top}$ aos vetores $Q_Nw_i$, com $G=LL^\top$. O cálculo intervalar de $L$ e dos produtos internos mantém recintos para essa definição exata.

O espaço $U$ dessas três novas direções e o complemento final $Q$ são ambos subespaços do antigo $Q_N$. Numa banda com concentração $g_i$ e símbolo limitado por $S_i$, o acoplamento $U\leftrightarrow Q$ do símbolo regular tem norma no máximo $S_i g_i$. Para os polos vale $2\|Q_N v\|^2$ com $v=e^{x/2}$. O termo de borda usa $\gamma\|P_U e\|\|Q e\|$. Os produtos internos dos $w_i$ com $e(x)=\sin(\Omega(a-x))/(\pi(a-x))$ são avaliados por seno e cosseno integrais, com o mesmo erro Hilbert nas células. Subtrair $P_N e$ e resolver com $L$ dá as três coordenadas ortonormais. As recintos de norma usam a norma exata do núcleo sinc e subtraem os quadrados das projeções.

| Cota de acoplamento do espaço acrescentado com o complemento final | Par | Ímpar |
| --- | ---: | ---: |
| Símbolo regular até 4500 | $2{,}929\times10^{-52}$ | $1{,}637\times10^{-52}$ |
| Polo | $9{,}819\times10^{-91}$ | $9{,}819\times10^{-91}$ |
| Borda | $3{,}971\times10^{-73}$ | $3{,}341\times10^{-73}$ |

No acoplamento entre a cabeça de Legendre $P_N$ e $U$, a transformada restrita ao primeiro espaço tem norma no máximo 1. A concentração de $U$ fornece então a cota $21\sqrt{\sum_i g_i}$. Para o polo usa-se $2\|P_Nv\|\|Q_Nv\|\le2\sqrt{5\cdot2^{-300}}$. Para a borda, usa-se $\gamma\|P_N e\|\|P_U e\|$ com as duas projeções calculadas. As cotas de norma para esses termos mistos são:

| Cota de acoplamento Legendre–acrescentado | Par | Ímpar |
| --- | ---: | ---: |
| Símbolo regular até 4500 | $7{,}842\times10^{-26}$ | $5{,}863\times10^{-26}$ |
| Polo | $3{,}134\times10^{-45}$ | $3{,}134\times10^{-45}$ |
| Borda | $1{,}782\times10^{-73}$ | $1{,}500\times10^{-73}$ |

Para qualquer novo vetor normalizado em $L^2([-a,a])$, Cauchy–Schwarz dá $|\widehat f(z)|\le\sqrt{2a}\exp(a|\Im z|)$. Logo as envoltórias por painel da GL120 continuam válidas nos elementos mistos e acrescentados, com erro em norma menor que $2{,}818\times10^{-96}$ na dimensão 3678. Essas verificações não montam os elementos da cabeça nem controlam os débitos de localização que nela incidem.

## Testemunha da cabeça suficiente

Seja $u=w_1/\|w_1\|$, no bloco 68, e $m=\int_{J_1}d_1(t)dt$. Esse vetor pertence ao espaço localizado e à cabeça enriquecida. Cauchy–Schwarz na frequência dá $\langle D_1 u,u\rangle\ge\|w_1\|^2/m$ para $D_1=E_1^*E_1$ da tabela superior. A cota dirigida é maior que $2{,}172039$ no setor par e $2{,}171802$ no ímpar. Para $0\le t\le T=4500$ e $\ell=5266{,}125$, o mesmo núcleo dá

$$
|(Fu)(t)|\le\frac{m}{\pi\|w_1\|}
\left(\frac1{\ell-t}+\frac1{\ell+t}\right).
$$

Integrar o quadrado pela desigualdade $(a+b)^2\le2(a^2+b^2)$ dá a contribuição do símbolo de baixa frequência menor que $0{,}010784$ em ambas as paridades. A primitiva de $e^{(1/2+it)x}$ dá contribuição de polo menor que $3{,}388\times10^{-7}$. A penalidade no complemento localizado anula-se em $u$. Os demais débitos são positivos antes da subtração.

No modelo suficiente que usa a tabela superior e $k=13/12$, o quociente de Rayleigh é menor que $-0{,}34226058$ no setor par e $-0{,}34200252$ no ímpar. Até a cobrança sem inflação por Young da mesma tabela força limites menores que $-0{,}16125728$ e $-0{,}16101899$.

Para distinguir o erro de tabela do custo de Young, reconstruímos o déficit local verdadeiro em células de $1/256$. Monotonicidade da digama deslocada e Taylor para os cossenos dão pesos inferiores e superiores. Os valores de $Fu$ no centro saem de diferenças de integrais seno. O erro da média de $|(Fu)(t)|^2$ usa o limite de sua segunda derivada obtido das três primeiras normas de $k_t$, $k_t'$ e $k_t''$. O quociente de Rayleigh para **o déficit local verdadeiro** está em $(1{,}97481838,1{,}99632204)$ no setor par e $(1{,}97459927,1{,}99610087)$ no ímpar. Com o fator $13/12$, até os pesos localmente refinados dão limites superiores de $-0{,}12860437$ e $-0{,}12836582$ para a cabeça suficiente. A próxima montagem exige reduzir o sobrepreço da tabela e substituir a inflação nesse bloco por um tratamento dirigido do acoplamento real. A testemunha diz respeito ao minorante suficiente e não decide o sinal da forma de Weil.

```sh
python -m NUMERIA_P93V87.enriched --verify NUMERIA_P93V87/enriched.json
python -O -m unittest NUMERIA_P93V87.test_enriched
```

[Certificado da base e da testemunha](enriched.json)
