from math import *
from inEnv import *
from inSolution import *
from vehicle import *
import numpy as np
import matplotlib.pyplot as plt
#from IPython.display import clear_output   # <- novo import

################################## MALHAS ###################################
# Malha não uniforme (senoidal)
x= np.zeros((npoints), dtype='float')
for i in range(0,npoints):
    x[i]= i*dx

################################## INICIALIZACAO #############################
# Condição inicial
Tinit= Tamb*np.ones((npoints), dtype='float')
Tinit[0]= Te
Tinit[-1]= Td

# Plot inicial
plt.plot(x,Tinit,'bo-')
plt.title("Condição inicial")
plt.xlabel("x [m]")
plt.ylabel("Temperatura [°C]")
plt.show()

################################ SOLUCAO #####################################
paramsvcl=()

carro= Vehicle()

T= Tinit.copy()

a= np.zeros((npoints,npoints))
b= np.zeros(npoints,dtype='float')

# Condições de contorno
dx0 = abs(x[1]-x[0])
dxN = abs(x[-1]-x[-2])

a[0,:] = 0
a[0,0] = -k/dx0 + h
a[0,1] =  k/dx0
b[0]   = h*Tvcl -qrvcl  # fluxo imposto [W/m²]

a[-1,:] = 0
a[-1,-2] = -k/dxN
a[-1,-1] = k/dxN + h
b[-1]    = h*Tamb

# Loop iterativo
Tprev= 0*Tinit
errPrev= 9999999
n=0

while errPrev >= stopErr:

    

    for i in range(1,npoints-1):
        dx1= abs(x[i-1] - x[i])
        dx2= abs(x[i]- x[i+1])
        c3= -dt*alpha/dx2**2
        c2= (dt*alpha)/(dx1*dx2**2)*(dx1+dx2)+1
        c1= -dt*alpha/(dx1*dx2)

        a[i,i-1]= c1
        a[i,i]= c2
        a[i,i+1]= c3

        b[i]= T[i]

    ai= np.linalg.inv(a)
    Tprev=T.copy()
    T= np.dot(ai,b)

    #errPrev=sum(abs(T-Tprev))
    carro.step()

    Tvcl= carro.get_surface_temperature(T[0])
    b[0]   = h*Tvcl -qrvcl
    
    print(carro.get_surface_temperature(T[0]))
    
    n+=1

    # Impressão de dados
    print('-------------------------------------------')
    print('Iteração =', n, ' | Tempo de simulação =', n*dt, 's')
    print('Norma da soma =', errPrev)
    print('Temperatura na saída =',T[-1],'°C')
    print('Temperatura da superfície do vcl =',T[0],'°C')

    plt.plot(x,T,'bo-')
    plt.pause(0.001)
    plt.clf()

plt.show()