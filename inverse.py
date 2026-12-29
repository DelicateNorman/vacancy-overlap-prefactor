"""Independent mode sums and image sums. Numerical diagnostics, not interval bounds."""
import mpmath as mp


def check(ok):
    if not ok:
        raise ValueError("mismatch")


def run(dps):
    mp.mp.dps = dps
    pi = mp.pi
    cnt = 0
    for T in map(mp.mpf, (5, 17, 41, 90)):
        def reg(x, sign):
            x = abs(x)
            if sign == 1:
                return -2*x/(pi**2*mp.expm1(2*x)) if x else -1/pi**2
            return -x/(pi**2*mp.sinh(x)) if x else -1/pi**2

        nmax = int(3*dps*T/pi**2)+10
        modes = [(j*pi/T, mp.sech(pi**2*j/T)) for j in range(1,nmax+1)]
        mmax = int(2*dps/T)+5
        for side in (1,-1):
            for sign in (1,-1):
                for x,y in [(mp.mpf(1)/4,mp.mpf(2)/5),(T/6,T/6),(T/3,T/5)]:
                    t = y if side==1 else T-y
                    modesum = (2/T)*mp.fsum(mp.sin(k*x)*mp.sin(k*t)*sign*v/(1-sign*v)
                                            for k,v in modes)
                    images = mp.fsum(reg(x-t+2*j*T,sign)-reg(x+t+2*j*T,sign)
                                      for j in range(-mmax,mmax+1))
                    pole = 0
                    if sign==1:
                        pole = 2/pi**2*((min(x,y) if side==1 else 0)-side*x*y/T)
                    check(abs(images+pole-modesum)<mp.mpf(10)**(8-dps))
                    if side==-1 and sign==1:
                        check(abs(images-pole-modesum)>mp.mpf("0.0001"))
                    cnt += 1
        logdet = 4*mp.fsum(mp.log(mp.tanh(pi*k)) for k,v in modes)
        ratio = mp.exp(logdet+T/2)*(pi/(2*T))**2
        print(dps, int(T), "determinant ratio minus one",mp.nstr(ratio-1,7))
        if T==90:
            check(abs(ratio-1)<mp.mpf("1e-32"))
    print(cnt,"inverse tests and",cnt//4,"wrong cross-end signs rejected at",dps,"digits")


if __name__ == "__main__":
    run(50)
    run(90)
