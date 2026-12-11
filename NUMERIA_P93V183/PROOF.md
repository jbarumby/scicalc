# V183 — Identidade dos blocos, orçamento e teste de Schur

## Montagem discreta

Seja $A_0$ a isometria dos $612=600+12$ modos anteriores e $F$ a isometria das 50 novas direções de Legendre. Defina $V=(I-A_0A_0^*)F$ e $J=F^*U_{600}$, onde $U_{600}$ contém os 12 vetores enriquecidos ortonormais. Como $F^*P_{600}=0$, a métrica de $[A_0,V]$ é $\operatorname{diag}(I,G)$, com $G=I-JJ^*$. Se $R$ é a transformação exata da cabeça, a métrica física depois de aplicar $\operatorname{diag}(R,I)$ é $\operatorname{diag}(R^*R,G)$.

Para cada nó, escrevemos $a_i=A_0^*k_{t_i}$, $v_i=V^*k_{t_i}$ e $q_i=w_i(s_i-\beta_j)$ na banda $j$. A parcela regular/direcional da soma V182 é

$$
C_{\mathrm{disc}}=\sum_{i\in\mathcal I}q_i(R^*a_i)v_i^*,\qquad
D_{\mathrm{disc}}=\sum_{i\in\mathcal I}q_i v_i v_i^* .
$$

O conjunto $\mathcal I$ contém os nós dos painéis montados. O núcleo direto já aplicou a mudança de coordenadas em $C_{\mathrm{disc}}$. Os blocos auxiliares publicados na V127 têm outra forma. O bloco nodal mede $144\times12$, enquanto o cruzado mede $612\times50$. [V127](../NUMERIA_P93V127/README.md) · [V142](../NUMERIA_P93V142/README.md) · [V182](../NUMERIA_P93V182/README.md)

## Consolidação e comparação

Na escala $2^{-768}$, cada entrada é um par de inteiros. A soma dos limites inferiores e a soma dos superiores são exatas. O replay verifica o contexto, a simetria de $D$ e a união disjunta dos painéis nas duas paridades. O incremento de V182 contém apenas 110–114. O cumulativo inclui a soma de V181 uma vez.

Se dois recintos são $[\ell,u]$ e $[\ell',u']$, a diferença está em $[\ell-u',u-\ell']$. Isso fornece cotas de Frobenius para $\Delta C$ e $\Delta D$. Com a cabeça fixa,

$$
\left\|\begin{pmatrix}0&\Delta C\\ \Delta C^*&\Delta D\end{pmatrix}\right\|
\le \|\Delta C\|_F+\|\Delta D\|_F .
$$

A sobreposição das entradas é um diagnóstico. A comparação com V118 exige bases, sinais, coordenadas, painéis, coeficientes e parcelas compatíveis. Uma comparação com a candidata completa exige as parcelas não discretas. O verificador de somas recebe recintos normalizados. O conversor sem perda do formato V182 depende dos arquivos originais.

## Orçamento por parcela

| Parcela | Lugar no cálculo | Evidência que falta para o teste final |
| --- | --- | --- |
| Cabeça V97 | Fixar a versão exata de $H$ e do $R$ da V122 | Cabeça, transformação e prova de identidade com a V182 |
| Soma regular e direcional V182 | Usar $C_{\mathrm{disc}}$ já transformado, somar $D_{\mathrm{disc}}$ | Recintos, ledger original, incremento e verificações V181/V182 |
| Omissões discretas | Debitar uma vez em norma do conjunto cruzado e diagonal | Recibos localizados V140/V141 e vínculo da partição com os mesmos nós |
| Diferença de $\beta$ | Debitar a diferença em relação à referência quando necessário | Identificação do símbolo da V118 e ligação ao núcleo V182 |
| Erro analítico GL144 | Manter a cota da regra completa, com suporte e métrica corretos | Recintos da regra, hipótese analítica e repartição entre a cabeça e os blocos novos |
| Borda, polos, escalar e reserva | Acrescentar as parcelas novas ao bloco correspondente, ou guardar um débito de norma provado | Vincular coeficientes e aproximações à cabeça e ao alvo reais |
| Métrica | Usar a métrica das coordenadas do piso reivindicado | Vincular $J$ e $R$ arquivados à montagem |

Para um débito de erro em norma, a relação é $H_{\mathrm{exato}}\succeq H_{\mathrm{ref}}-eI$ nas coordenadas em que $e$ foi demonstrado. Se a cota de um erro já está incluída na cabeça fixa, uma extensão pode exigir o débito correspondente à nova métrica. A cabeça herda a dedução uma única vez. Os intervalos da soma discreta incluem erros de arredondamento e os recintos dos integrandos usados. A diferença entre a regra e a integral exige a cota analítica separada.

A ponte beta preserva $a_i,v_i,w_i,H$. Para $\|a_i\|,\|v_i\|\le2$, $\|R\|\le10^{57}$, $|\Delta\beta_j|\le\delta_j$ e pesos positivos somando $S_j$ por banda, seu custo é limitado por $4\sum_j S_j\delta_j(10^{57}+1)$. A reprodução exata fica abaixo de $10^{-214}$ com os recintos MPFR arquivados. O programa recalcula os sete coeficientes a partir das rotinas históricas. Os 95 painéis analíticos usam a estimativa de Riccati e contribuem com menos de $2\times10^{-29}$ sob as premissas publicadas. O limite combinado de $10^{-8}$ para as 101 omissões já inclui as 95 analíticas. [V130](../NUMERIA_P93V130/README.md) · [V135](../NUMERIA_P93V135/README.md) · [V141](../NUMERIA_P93V141/README.md)

## Teste dirigido

Considere a matriz deslocada $M_h=M-hG_{\mathrm{coord}}-eI$ com blocos $A,C,D$. Após provar $A\succeq aI$ com $a>0$, fixe um $Y$ diádico e forme $E=C-AY$. Segue que

$$
\begin{aligned}
D-C^*A^{-1}C
&= D-C^*Y-Y^*C+Y^*AY-E^*A^{-1}E \\
&\succeq D-C^*Y-Y^*C+Y^*AY-a^{-1}E^*E .
\end{aligned}
$$

O programa verifica a última expressão por recintos dirigidos. A proposta $Y$ pode vir de uma solução em pontos médios, pois a prova usa o resíduo validado. A métrica identidade testa um piso nas coordenadas da matriz. O piso na norma física pede a métrica física transformada e sua positividade.

A fórmula escalar da V132 requer $D-C^*C/\gamma_0\succeq sI$, $D\preceq dI$ e $A\succeq\gamma_1 I$. Em particular $C^*C\preceq\gamma_0(d-s)I$. Para $0\le h<\gamma_1$ a cota é

$$
s-h-\max\{0,\gamma_0/(\gamma_1-h)-1\}(d-s).
$$

Uma cota inferior para o complemento de Schur exato, por si só, é insuficiente para inferir $D-C^*C/\gamma_0\succeq sI$. As entradas racionais e as desigualdades da candidata precisam dos recintos V120/V122 originais.

A distância entre $\tau'=47/16384$ e $\tau=23/8192$ é exatamente $1/16384$. Se a referência satisfizer o piso intermediário com a métrica identidade nas coordenadas auditadas, após os limites publicados para omissões e beta restam pelo menos $1/16384-10^{-8}-10^{-214}$ para os outros erros nessas coordenadas. Usa-se o teste direto em $\tau$ ou a transferência a partir de $\tau'$ com o débito total provado. A V183 reproduz a aritmética da reserva e o teste dirigido em instâncias de controle. A avaliação da candidata V118 e da cabeça real segue bloqueada pelos insumos enumerados.
