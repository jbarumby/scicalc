# Débito ordinário direto no espaço enriquecido

O cálculo usa o artefato autenticado da Gram V.88 e a tabela V.86 vinculada pelos hashes do certificado. São 36.990 células ordinárias depois de retirar os blocos excepcionais 68, 175 e 424. Cada peso da tabela ordinária recebe exatamente o fator de Young da V.87. A mesma fórmula de interpolação racional em 120 nós e a mesma normalização por Cholesky da Gram após remover 600 modos definem os 12 vetores ortonormais em cada paridade.

## Transformada projetada com sinais

Na paridade $p$, a transformada unitária restrita às frequências positivas tem núcleo físico $k_t(x)=\cos(tx)/\sqrt\pi$ ou $\sin(tx)/\sqrt\pi$. Escreva $Q=I-P_{600}$, $x=at$, $y=as$, $u_n(x)=xj_n(x)$ e $\sigma=(-1)^p$. Para frequências nos suportes ordinário e excepcional, $t\ne s$, vale

$$
\langle k_t,Qk_s\rangle=
\frac1\pi\left[
u_{1200}(x)u_{1199}(y)\left(\frac1{t-s}+\frac\sigma{t+s}\right)
-u_{1199}(x)u_{1200}(y)\left(\frac1{t-s}-\frac\sigma{t+s}\right)\right].
$$

Para verificar a identidade, tome $W_n=j_{n+1}(x)j_n(y)-j_n(x)j_{n+1}(y)$. A recorrência esférica dá $(2n+1)(1/x-1/y)j_n(x)j_n(y)=W_n-W_{n-1}$. A soma finita telescopa e $W_{-1}=\sin(x-y)/(xy)$. A soma total é $\operatorname{sinc}(x-y)$ por Parseval na base de Legendre. Separar os graus pares ou ímpares usa $j_n(-y)=(-1)^n j_n(y)$. Assim, a projeção no complemento pode ser avaliada com somente os dois valores terminais da recorrência.

Para cada centro excepcional $c$ e raio $r$, consolidamos em Arb os momentos de $(s-c)^m$ até $m=23$ dos pesos transformados, com os fatores $u_{1199}$ ou $u_{1200}$ avaliados nos nós originais. Série geométrica nos denominadores $t-s$ e $t+s$ preserva os sinais do produto. A cauda de cada expansão, quando $|s-c|\le r<|t-c|$, recebe a cota $r^{24}/(|t-c|^{24}(|t-c|-r))$, e analogamente na reflexão. A diferença entre as direções discretizadas e as exatas entra como erro Hilbert da V.88 transportado pela inversa intervalar do fator triangular.

A recorrência para os valores terminais usa pontos médios diádicos e acumula os erros locais pela norma preservada da recorrência esférica. Para a seleção de células, a energia de $u_n=xj_n(x)$ dá $|u_n(x)|\le [1-n(n+1)/x^2]^{-1/2}$. Com efeito, a energia $u_n'^2+(1-n(n+1)/x^2)u_n^2$ cresce no regime oscilatório e tende a 1. Arb verifica $|u_n(x)|<51/50$ para $n=1199,1200$ em todos os argumentos ordinários. A integração dos envelopes quadráticos por células controla a parte restante como operador positivo de traço pequeno.

## Integração e ordem de Loewner

O procedimento determinístico separou 3.416 células para quadratura GL3 dirigida. Seja $S$ a matriz de produtos assinados dos valores ortonormais nos nós, com os pesos dirigidos. Para cada produto, Cauchy–Schwarz limita a derivada de ordem 6 por $(2a/\pi)(2a)^6$. GL3 e a integral coincidem para o Taylor de grau cinco. Ambas as medidas são positivas e têm a mesma massa. Após somar as massas e aplicar a cota de norma para uma matriz de ordem 12, o erro $\varepsilon$ fica abaixo de $3{,}420298\times10^{-5}$.

Para as 33.574 células restantes, o cálculo da soma de envelopes dirigidos dá traço $\tau<0{,}003903224589$. Como a parte restante é positiva, o débito ordinário $D_{\rm ord}$ satisfaz

$$
S-\varepsilon I\preceq D_{\rm ord}\preceq S+(\varepsilon+\tau)I.
$$

O JSON conserva os elementos assinados de $S$ como intervalos diádicos. A última cota escalar entra uma única vez no teste reduzido da cabeça. Cholesky intervalar de $bI-S$ valida o limite superior espectral da parcela ativa.

| Cota superior | Par | Ímpar |
| --- | ---: | ---: |
| Espectro de $S$ | $0{,}011779216795$ | $0{,}011802348101$ |
| Espectro de $D_{\rm ord}$ | $0{,}015716644354$ | $0{,}015739775660$ |

As cotas finais melhoram por mais de 3.700 vezes o majorante conservador da V.88. Elas controlam a compressão às 12 direções e o respectivo débito no teste reduzido. Os acoplamentos ordinários com toda a parte polinomial ainda exigem recintos próprios.

```sh
python -O -m NUMERIA_P93V89.ordinary --verify NUMERIA_P93V89/ordinary.json
python -m unittest NUMERIA_P93V89.test_ordinary
```

[Certificado do débito ordinário](ordinary.json)
