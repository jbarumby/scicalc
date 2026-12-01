# V77 — directional dilation estimate and logarithmic absorption

Continuation of V76, conditional on V75 full-head closure. No new matrix certificate. Use the same unitary dilation, Fourier normalization dω=dt/(2π), and width a (1.416606<a<1.416607). Set h=r-1 in [0,10^-18]. Then 2ra<log19, so the exact same eleven prime powers are involved. V76 passed CI. V73 is still running at preparation.

## High-frequency absorption

Let A_q=2 log(p)/sqrt(q) for prime powers q (including 17). Rational outward estimates give sum A_q<12, sum A_q log(q)<23, sum A_q log(q)^2<50. In fact the displayed upper bounds are 11.664652724944267, 22.81299000197937 and 49.658749668612906. The exact prime perturbation in Fourier coordinates is bounded in magnitude by min(24,23h|t|), because 1-1/r<=h. Reopening the V75 lower bound, retain above Omega=10^7 the surplus left after the high-frequency edge charge for 17. By the Binet estimate and monotonicity of the correction terms this surplus is at least L+log(|t|/Omega), L=139/10000. Its lower bound at Omega is >0.0139026. For Omega<=|t|<=R=10^18 the function L+log(|t|/Omega)-23h|t| is concave. Its values at both endpoints are positive for all h<=10^-18: L>23h_max Omega, and L+log(R/Omega)>25.3423>23h_max R=23. Above R the increasing surplus exceeds 24. Consequently all prime perturbation above Omega is absorbed. This argument uses the retained positive contribution in the original form, not an extra bound inferred from M_a alone.

V76 bounds archimedean and pole losses by 3h and 25h respectively. The remaining prime perturbation is bounded by 23h Omega. Hence W_{ra}(U_r f)>=<M_a f,f>-K h||f||², K=230000028, a reduction by 1.69565e13 relative to the V76 constant. Conditional on a certified common full head floor alpha>0, m=BRIDGE*min(alpha,mu), h=min(10^-18,m/(2K)) gives W_{ra}>=m/2 I. At hypothetical alpha=10^-80 and a=1.416606672028109 the increment is 3.07919e-89; not a crossing of 19.

## Directional sufficient head condition

Write u=1-1/r, 0<=u<=h. For t>=0 and x=t log(q), Taylor's theorem gives cos(x-u x)-cos(x)<=u x sin(x)+(u x)^2/2. Sum the signed first-order contributions before taking their positive part. Define L_+(t)=[t sum_q A_q log(q) sin(t log(q))]_+; extend evenly to negative t. Then on |t|<=Omega the loss is at most h L_+(t)+25 h² t². With the V76 archimedean/pole estimates define the positive bounded operator

V=28 I+F_a^* m_{1_{|t|<=Omega}(L_+(t)+25 h_max t²)} F_a.

Its norm is < B=230000029, since 25 h_max Omega²=0.0025<1. We have W_{ra}(U_r f)>=<M_a f,f>-h<Vf,f>. This majorant preserves cancellations between different prime frequencies before taking the positive part; it is not claimed to preserve every signed term. Let f=p+q, z=q+Ep, E=D^-1 C*, ||E||<tau=1/16000 by V75. Then

<Vf,f> <= 2<Vp,p>+2B||q||² <=2<Vp,p>+4B||z||²+4B tau²||p||².

Combining with the completed square gives W_{ra}>=< (H_71-2h PVP-4h B tau² I)p,p>+(mu-4hB)||z||². The second coefficient exceeds mu/2 for h<=h_max. Therefore it suffices to certify the new directional head at the FULL cut 3230 in both parities. If it has floor alpha_h>0, the new whole-window floor is >= BRIDGE*min(alpha_h,mu/2). The source V71 checkpoint must remain at its original width; the additional debit is a new head correction, not a relabelled exact matrix at ra.

For illustration only, phi_0=1/sqrt(2a) has |F phi_0(t)|²<=2/(a t²); its first absolute frequency moment restricted to |t|<=Omega is at most 1+2 log(Omega)/(pi a). Consequently <V phi_0,phi_0><220 and the directional debit per unit h on that vector is <444 after Schur, instead of the uniform 230000028. This is not a bound on the least-eigenvalue direction or on all head directions. No full directional Gram is assembled; it involves frequencies up to Omega and requires a validated integration scheme (not the existing GL120 error bound). A positive-part majorant is not analytic at its sign changes. One must not reuse historical GL120 envelopes blindly.

## Replay

Run directional.py and test_directional.py in normal and optimized Python. The standalone package includes a copy of V76 stability.py; the repository uses the original V76 module. Ten local test executions passed; constants JSON identical. Tests certify scalar comparisons, not the functional proof. No RH claim. Next priority remains authenticated continuation to full cut 3230; directional numerical experiments are optional until the complete head floor is available.
