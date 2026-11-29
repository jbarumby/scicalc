# P93-V.47 — limites por símbolo e progressão 1500

Evidência histórica consultada: V43 run 46199109865, V44 run 46199355152 (800 e 1000, ambas paridades, TARGET_CERTIFIED), V46 run 46200412178 (ambos candidatos 3137/3150 até 600). Mantém corte exterior 3309, T=4500, localização 600, 512 bits, GL120 e a largura histórica.

Escrevendo x=cos(t log 2), a contribuição 2,4,8 é log(2)[2 sqrt(2)x³+2x²-x/sqrt(2)-1]. O polinômio é >= -6/5 por grade racional com passo 1/1000 e Lipschitz 14. A contribuição 3,9 tem mínimo -11 log(3)/12 por completar o quadrado. Os quatro primos restantes têm soma absoluta limitada por frações. Logo S9(t)>-7.65; o limite superior histórico S9<10 permanece. Binet, monotonicidade de log e limites racionais de pi dão caps 19, 10.8, 11.5, 11.9, 12.2, 12.2, 12.3, incluindo o minúsculo ajuste espectral exterior 9*8*18²*3e-71. Não se muda o W exterior. Cotas para log usam série atanh com resto geométrico. Sem float no verificador.

A penalidade de cada Gram é multiplicada por cap_j²/361, mantendo os pesos, piso interno, polos e borda V46. Como Gram_j>=0, a condição suficiente reforçada fica maior na ordem de Loewner, portanto herda a positividade dos prefixos V46 de 600. A última banda tem fator 15129/36100, redução de 58.09%. Não é uma estimativa de ganho de autovalor mínimo.

O workflow executa dois jobs independentes: (a) minorante original, mantendo o replay exato de 400/600, seguindo 800/1000/1250/1500; (b) condição reforçada para N=3150, 200/400/600/800/1000/1250/1500. Cada estágio usa apenas as colunas novas, guarda diagnósticos e só prossegue após ambas paridades. Não atribuir a uma falha de CI um sinal negativo matemático. Ainda não há certificado integral da cabeça ou do cruzamento de 16. Nenhuma alegação de resultado novo de Arb antes de executar.

Reprodução racional: python -m NUMERIA_P93V47_CAPS.capped_bands, repetir com -O. Execução matricial: python -O -m NUMERIA_P93V47_CAPS.reinforced --target 1500 --out results; ou trocar reinforced por baseline.
