from math import *
from inEnv import *
from inSolution import *
import numpy as np
import matplotlib.pyplot as plt

class Vehicle:
    def __init__(self, lvcl=0.5, kvcl=71, rhovcl=7800, cpvcl=500,  # propriedades do sólido (carcaça do carro)
                 hvcl=1500, Tamb=25, q_motor=50000, npoints=20, dt=10):
        self.lvcl = lvcl
        self.kvcl = kvcl
        self.rhovcl = rhovcl
        self.cpvcl = cpvcl
        self.alpha = kvcl/(rhovcl*cpvcl)
        self.hvcl = hvcl
        self.Tamb = Tamb
        self.q_motor = q_motor  # fluxo vindo do motor (W/m²)
        self.npoints = npoints
        self.dt = dt
        
        # Malha
        self.dx = lvcl/npoints
        self.x = np.linspace(0, lvcl, npoints)
        
        # Temperatura inicial
        self.T = Tamb*np.ones(npoints)
        
        # Matrizes do sistema
        self.a = np.zeros((npoints,npoints))
        self.b = np.zeros(npoints)
    
    def step(self):
        """Avança a solução em um passo de tempo"""
        a = self.a
        b = self.b
        T = self.T.copy()
        npoints = self.npoints
        kvcl = self.kvcl
        hvcl = self.hvcl
        dx = self.dx
        dt = self.dt
        alpha = self.alpha
        Tamb = self.Tamb
        q_motor = self.q_motor

        # Condições de contorno
        dx0 = dx
        dxN = dx
        a[0,:] = 0
        a[0,0] = -kvcl/dx0
        a[0,1] =  kvcl/dx0
        b[0]   = -q_motor   # entrada de calor do motor

        a[-1,:] = 0
        a[-1,-2] = -kvcl/dxN
        a[-1,-1] = kvcl/dxN + hvcl
        b[-1]    = hvcl*Tamb

        # Nós internos
        for i in range(1,npoints-1):
            dx1= dx
            dx2= dx
            c3= -dt*alpha/dx2**2
            c2= (dt*alpha)/(dx1*dx2**2)*(dx1+dx2)+1
            c1= -dt*alpha/(dx1*dx2)

            a[i,i-1]= c1
            a[i,i]= c2
            a[i,i+1]= c3

            b[i]= T[i]

        # Resolve sistema
        ai= np.linalg.inv(a)
        self.T= np.dot(ai,b)
    
    def get_surface_temperature(self,Tamb):
        """Temperatura da superfície externa (em contato com o ar)"""
        return self.T[-1]
    
if __name__ == "__main__":
    carro = Vehicle()
    print(carro.get_surface_temperature(25))
    tempo=[]
    temperaturas=[]
    iter=0
    while iter <=10000000:
        carro.step()
        print(carro.get_surface_temperature(25))
        iter+=1
        tempo.append(iter*dt)
        temperaturas.append(carro.T[0])
        plt.plot(tempo,temperaturas,'bo-')
        plt.pause(0.001)
        plt.clf()
