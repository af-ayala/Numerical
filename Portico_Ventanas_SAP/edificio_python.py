# %% [markdown]
# ![image.png](attachment:image.png)

# %% [markdown]
# # Procedimiento

# %% [markdown]
# ![image.png](attachment:image.png)

# %% [markdown]
# ![image.png](attachment:image.png)

# %% [markdown]
# ![image-2.png](attachment:image-2.png)

# %% [markdown]
# ![image-2.png](attachment:image-2.png)

# %% [markdown]
# # Crear la geometría y definir condiciones de borde

# %% [markdown]
# <!-- Lo más facil para este caso es hacerlo en un programa que tenga interfaz gráfica, tal como el SAP o bien el autocad -->

# %% [markdown]
# # 1. solución en código desde cero, sin usar ningún programa

# %%
# DEPENDENCIAS
import copy #..............................Crea copias de objetos en la memoria
import numpy as np #.......................Numpy para trabajar con matrices
from glob import glob #....................Permite verificar que el archivo existe antes de importar
import ipywidgets as widgets #.............Funcionalidad de control de widgets
from numpy import genfromtxt #.............Importación de datos de estructura desde csv
import matplotlib.pyplot as plt #..........Funcionalidad de ploteo 
import matplotlib.patches as patch #.......Para el ploteo de shape 2D 

# %%
nodes = genfromtxt('data/Vertices.csv', delimiter=',') 
xFieldMax = np.max(nodes[:,0])
yFieldMax = np.max(nodes[:,1])

# %%
nodes

# %%
elements = genfromtxt('data/Elements.csv', delimiter=',')
elements = np.int_(elements) 

# %%
elements

# %%
# restricciones
restraintNodes = genfromtxt('data/Restraint-Nodes.csv', delimiter=',')

# %%
restraintNodes

# %%
restraintData = genfromtxt('data/Restraint-DoF.csv', delimiter=',')
restraintData = np.int_(restraintData) #Convertir definiciones de los miembros de float a int
flatData = restraintData.flatten() #Aplanar datos de los DoF
restrainedDoF = flatData[np.nonzero(flatData)[0]].tolist() #Eliminar los ceros de los datos del DoF

# %% [markdown]
# # RESOLVEMOS CONSIDERANDO ESFUERZO PLANO

# %% [markdown]
# ![image.png](attachment:image.png)

# %%
# datos del material

E = 23.41*10**9 #(N/m^2) Modulo de Young de un concreto de f'c = 250kg/cm2
nu = 0.2 #Relación de Poisson

##Matriz de material de esfuerzo plano
C = (E/(1-nu**2))*np.array([[1, nu, 0],[nu, 1, 0],[0, 0, (1-nu)/2]]) 
t = 0.4 #(m) Espesor del elemento

# %%
#PARAMETROS DEL ESQUEMA DE GAUSS-LEGENDRE
alpha = [1,1] #Pesos
sp = [-0.5773502692,0.5773502692] #Puntos de muestreo

#ASIGNAR CARGAS PUNTUALES
P = 0 #(N) Magnitud y dirección (mediante el signo) de la carga puntual
pointLoadAxis = 'x' #Eje global a lo largo del cual se aplican las cargas puntuales

gamma = 2400 #(kg/m^3) Densidad del concreto
swt = True #Marcar para tener en cuenta el peso propio o no

# %%
fig = plt.figure() 
axes = fig.add_axes([0.1,0.1,2,1.5]) 
fig.gca().set_aspect('equal', adjustable='box')

for n, ele in enumerate(elements):
    
    #Identifique los números de nodo para este elemento
    node_1 = ele[0] #Numero de nodo para el nodo 'local 1' (superior-derecho)
    node_2 = ele[1] #Numero de nodo para el nodo 'local 2' (superior-izquierdo)
    node_3 = ele[2] #Numero de nodo para el nodo 'local 3' (inferior-izquierdo)
    node_4 = ele[3] #Numero de nodo para el nodo 'local 4' (inferior-derecho)
    
    #Cree una matriz de coordenadas x e y para este elemento    
    x = np.array([nodes[node_1-1,0], 
                  nodes[node_2-1,0],
                  nodes[node_3-1,0],
                  nodes[node_4-1,0]])
    
    y = np.array([nodes[node_1-1,1], 
                  nodes[node_2-1,1],
                  nodes[node_3-1,1],
                  nodes[node_4-1,1]])   
    
    #Plot del patch 2D para cada elemento
    axes.add_patch(patch.Polygon(xy=list(zip(x,y)), facecolor ='gray', alpha=0.2)) #Relleno del Patch
    axes.add_patch(patch.Polygon(xy=list(zip(x,y)), fill=None, edgecolor='gray', alpha=1)) #Contorno del Patch
    axes.plot(x,y,'go', markersize=1) #Nodos

maxX = nodes.max(0)[0]
maxY = nodes.max(0)[1]
minX = nodes.min(0)[0]
minY = nodes.min(0)[1]
x_margin = 0.2
y_margin = 0.2
axes.set_xlim([minX-x_margin,maxX+x_margin])
axes.set_ylim([minY-y_margin,maxY+y_margin])
axes.set_xlabel('Coordenada - X (m)')
axes.set_ylabel('Coordenada - Y (m)')
axes.set_title('Estructura a analizar')
plt.savefig("geometria.png", bbox_inches='tight')


# %% [markdown]
# ### Construir el vector de fuerza global y agregue las fuerzas puntuales

# %%
forceVector = np.array([np.zeros(len(nodes)*2)]).T #Inicializa un vector vacio de fuerza
forceVector[50] = 78453.2 #op load story1 (en KN)
forceVector[30] = 176519.7 #op load story2
forceVector[8] = 269682.88 #op load story3
forceVector[264] = 343232.8 #op load story4
forceVector[244] = 470719.2 #op load story5
forceVector[4] = 539365.8 #op load story6

# %% [markdown]
# ### Calcule las fuerzas del peso propio y agréguelas al vector de fuerza global
# Implemente la integración numérica (con n=1 punto de muestra por dimensión)

# %%
SW_at_supports = np.empty((0,2))#Inicializar un contenedor de fuerza SW
if(swt):   
    
    #Definir las fuerzas del cuerpo (fuerza de peso propio en este caso)
    rho = np.array([[0],[-gamma*9.81]])

    #Recorrer cada elemento
    for n, ele in enumerate(elements):

        #Identifique los números de nodo para este elemento
        node_1 = ele[0] #Numero de nodo para el nodo 'local 1' (superior-derecho)
        node_2 = ele[1] #Numero de nodo para el nodo 'local 2' (superior-izquierdo)
        node_3 = ele[2] #Numero de nodo para el nodo 'local 3' (inferior-izquierdo)
        node_4 = ele[3] #Numero de nodo para el nodo 'local 4' (inferior-derecho)

        #Cree una matriz de coordenadas x e y para este elemento    
        x = np.array([nodes[node_1-1,0], 
                      nodes[node_2-1,0],
                      nodes[node_3-1,0],
                      nodes[node_4-1,0]])

        y = np.array([nodes[node_1-1,1], 
                      nodes[node_2-1,1],
                      nodes[node_3-1,1],
                      nodes[node_4-1,1]]) 

        #Parámetros de Gauss para un único punto de muestreo (n=1)
        #Un punto de muestra es suficiente porque sw es una constante
        r=0 #Ubicación del muestreo a lo largo del eje r
        s=0 #Ubicación del muestreo a lo largo del eje s
        a=2 #ponderacion (peso)

        #Funciones de forma
        h1 = 0.25*(1+r)*(1+s)
        h2 = 0.25*(1-r)*(1+s)
        h3 = 0.25*(1-r)*(1-s)
        h4 = 0.25*(1+r)*(1-s)

        #Derivadas parciales de las funciones de forma
        dh1dr = 0.25*(1+s)
        dh2dr = -0.25*(1+s)    
        dh3dr = -0.25*(1-s)    
        dh4dr = 0.25*(1-s)    

        dh1ds = 0.25*(1+r)
        dh2ds = 0.25*(1-r)
        dh3ds = -0.25*(1-r)
        dh4ds = -0.25*(1+r)

        #Componentes del Jacobiano
        dxdr = x[0]*dh1dr + x[1]*dh2dr + x[2]*dh3dr + x[3]*dh4dr
        dxds = x[0]*dh1ds + x[1]*dh2ds + x[2]*dh3ds + x[3]*dh4ds
        dydr = y[0]*dh1dr + y[1]*dh2dr + y[2]*dh3dr + y[3]*dh4dr
        dyds = y[0]*dh1ds + y[1]*dh2ds + y[2]*dh3ds + y[3]*dh4ds

        #Calcular el jacobiano, y su determinada
        J = np.matrix([[dxdr, dydr],[dxds, dyds]])
        detJ = np.linalg.det(J)

        #Compilar la matriz de interpolación de desplazamiento de funciones de forma
        Hv = np.matrix([[h1, 0, h2, 0, h3, 0, h4, 0],
                         [0, h1, 0, h2, 0, h3, 0, h4]])

        #Calcular el vector de fuerzas de cuerpo del elemento.
        Fe_b = a*a*Hv.T*rho*detJ*t

        #Índices de matriz de rigidez primaria asociados con cada nodo
        i1x = 2*node_1-2 #índice para DoF horizontal para el nodo 1 (superior derecho)
        i1y = 2*node_1-1 #índice para DoF vertical para el nodo 1 (superior derecho)
        i2x = 2*node_2-2 #índice para DoF horizontal para el nodo 2 (superior izquierdo)
        i2y = 2*node_2-1 #índice para DoF vertical para el nodo 2 (superior izquierdo)
        i3x = 2*node_3-2 #índice para DoF horizontal para el nodo 3 (inferior izquierdo)
        i3y = 2*node_3-1 #índice para DoF vertical para el nodo 3 (inferior izquierdo)
        i4x = 2*node_4-2 #índice para DoF horizontal para el nodo 4 (inferior derecho)
        i4y = 2*node_4-1 #índice para DoF vertical para el nodo 4 (inferior derecho)

        indices = [i1x,i1y,i2x,i2y,i3x,i3y,i4x,i4y] #Vector de índices
        forceVector[indices] = forceVector[indices] + Fe_b #Asignar las fuerzas de los elementos en el vector de fuerza global

        #Comprobar SW en nodos restringidos
        ele_DoF = [x + 1 for x in indices][1:9:2] #Vector reducido del DoF vertical para el elemento   
        intersect, indA, indB = np.intersect1d(ele_DoF, restrainedDoF, assume_unique=True, return_indices=True)        

        if(len(intersect)>0):                       
            indA_ = 2*indA[0]+1 #Índice de los DoF restringidos (dentro del registro de todas los DoF del elemento)                                  
            F_node = Fe_b[indA_] #Fuerza de peso propio vertical aplicada al nodo restringido
            restIndex = intersect[0]-1 #Índice del DoF vertical restringid (dentro del registro de todos los DoF de la estructura)
            
            #Datos del paquete para usar más adelante
            supportSW = np.array([restIndex, F_node.item()])
            SW_at_supports = np.append(SW_at_supports, [supportSW], axis=0) #Almacenar DoF vertical en soporte y fuerza para ser añadido
            

# %% [markdown]
# ### Defina una función para calcular la matriz de rigidez del elemento
# Función para construir una matriz de rigidez del elemento de 8x8

# %%
def calculateKE(alpha,sp,x,y):
    KE = np.zeros([8,8]) #Inicializa la matriz de rigidez del elemento

    #Suma en todos los puntos de muestra 'r'
    for i, r in enumerate(sp):

        #Suma en todos los puntos de muestra 's'
        for j, s in enumerate(sp):

            #Derivadas parciales de las funciones de forma
            dh1dr = 0.25*(1+s)
            dh2dr = -0.25*(1+s)    
            dh3dr = -0.25*(1-s)    
            dh4dr = 0.25*(1-s)    

            dh1ds = 0.25*(1+r)
            dh2ds = 0.25*(1-r)
            dh3ds = -0.25*(1-r)
            dh4ds = -0.25*(1+r)

            #Componentes del Jacobiano
            dxdr = x[0]*dh1dr + x[1]*dh2dr + x[2]*dh3dr + x[3]*dh4dr
            dxds = x[0]*dh1ds + x[1]*dh2ds + x[2]*dh3ds + x[3]*dh4ds
            dydr = y[0]*dh1dr + y[1]*dh2dr + y[2]*dh3dr + y[3]*dh4dr
            dyds = y[0]*dh1ds + y[1]*dh2ds + y[2]*dh3ds + y[3]*dh4ds

            #Calcular el jacobiano, su inversa y determinada
            J = np.matrix([[dxdr, dydr],[dxds, dyds]])
            invJ = J.I
            detJ = np.linalg.det(J)

             #Compile las matrices que contengan las derivadas parciales de H1 y H2 para calcular B
            dH1 = np.matrix([[dh1dr, 0, dh2dr, 0, dh3dr, 0, dh4dr, 0],
                             [dh1ds, 0, dh2ds, 0, dh3ds, 0, dh4ds, 0]])

            dH2 = np.matrix([[0, dh1dr, 0, dh2dr, 0, dh3dr, 0, dh4dr],
                             [0, dh1ds, 0, dh2ds, 0, dh3ds, 0, dh4ds]])

            #Calcule la matriz de deformación-desplazamiento para este punto para este punto de muestreo
            B = np.matrix([[1,0],[0,0],[0,1]])*invJ*dH1 + np.matrix([[0,0],[0,1],[1,0]])*invJ*dH2

            #Calcule la contribución de la matriz de rigidez para este punto de muestreo
            KE = KE + alpha[i]*alpha[j]*t*B.T*C*B*detJ  
    return KE

# %% [markdown]
# ### Construir la matriz de rigidez primaria, $Kp$

# %%
nDoF = np.amax(elements)*2 #Número total de grados de libertad en el problema
Kp = np.zeros([nDoF,nDoF]) #Inicializar la matriz de rigidez primaria

for n, ele in enumerate(elements):
    
    #Identifique los números de nodo para este elemento
    node_1 = ele[0] #Numero de nodo para el nodo 'local 1' (superior-derecho)
    node_2 = ele[1] #Numero de nodo para el nodo 'local 2' (superior-izquierdo)
    node_3 = ele[2] #Numero de nodo para el nodo 'local 3' (inferior-izquierdo)
    node_4 = ele[3] #Numero de nodo para el nodo 'local 4' (inferior-derecho)
    
    #Cree una matriz de coordenadas x e y para este elemento    
    x = np.array([nodes[node_1-1,0], 
                  nodes[node_2-1,0],
                  nodes[node_3-1,0],
                  nodes[node_4-1,0]])
    
    y = np.array([nodes[node_1-1,1], 
                  nodes[node_2-1,1],
                  nodes[node_3-1,1],
                  nodes[node_4-1,1]])       
    
    #Calcular la matriz de rigidez del elemento
    KE = calculateKE(alpha,sp,x,y)
    
    #Índices de matriz de rigidez primaria asociados con cada nodo
    i1x = 2*node_1-2 #índice para DoF horizontal para el nodo 1 (superior derecho)
    i1y = 2*node_1-1 #índice para DoF vertical para el nodo 1 (superior derecho)
    i2x = 2*node_2-2 #índice para DoF horizontal para el nodo 2 (superior izquierdo)
    i2y = 2*node_2-1 #índice para DoF vertical para el nodo 2 (superior izquierdo)
    i3x = 2*node_3-2 #índice para DoF horizontal para el nodo 3 (inferior izquierdo)
    i3y = 2*node_3-1 #índice para DoF vertical para el nodo 3 (inferior izquierdo)
    i4x = 2*node_4-2 #índice para DoF horizontal para el nodo 4 (inferior derecho)
    i4y = 2*node_4-1 #índice para DoF vertical para el nodo 4 (inferior derecho)

    indices = [i1x,i1y,i2x,i2y,i3x,i3y,i4x,i4y] #Vector of indices

    indexArray = np.ix_(indices,indices) 
    Kp[indexArray] = Kp[indexArray] + KE #Asigne la matriz de rigidez del elemento a la matriz de rigidez primaria
    

# %% [markdown]
# ### Extraer la matriz de rigidez de la estructura, $Ks$

# %%
restrainedIndex = [x - 1 for x in restrainedDoF] #Índice para cada DoF restringido (lista de comprensión)

#Reducir a la matriz de rigidez de la estructura eliminando filas y columnas para los DoF restringidos
Ks = np.delete(Kp,restrainedIndex,0) #Elimina filas
Ks = np.delete(Ks,restrainedIndex,1) #Elimina columnas
Ks = np.matrix(Ks) #Convierte Ks de numpy.ndarray a numpy.matrix para usar la función de invertir incorporada

# %% [markdown]
# ### Resolver los desplazamientos

# %%
forceVectorRed = copy.copy(forceVector) #Haga una copia de forceVector para que la copia se pueda editar, dejando el original sin cambios
forceVectorRed = np.delete(forceVectorRed,restrainedIndex,0) #Eliminar las filas correspondientes a los DoF restringidos
U = Ks.I*forceVectorRed

# %%
# U

# %% [markdown]
# ### Resolver las reacciones

# %%
#Construir el vector de desplazamiento global
UG = np.zeros(nDoF) #Inicialice una matriz para contener el vector de desplazamiento global
c=0 #Inicialice un contador para rastrear cuántas restricciones se han impuesto
for i in np.arange(nDoF):    
    if i in restrainedIndex:
        #Imponer desplazamiento cero
        UG[i] = 0        
    else:
        #Asignar desplazamiento real
        UG[i] = U[c]
        c=c+1

UG = np.array([UG]).T  
FG = np.matmul(Kp,UG)

# %% [markdown]
# ### Ploteo de la forma deformada

# %%

fig = plt.figure() 
axes = fig.add_axes([0.1,0.1,2,1.5]) 
fig.gca().set_aspect('equal', adjustable='box')

dFac = 100 #Factor de escala de la deflección
x_margin = 1 #Margen horizontal para el ploteo
y_margin = 1 #Margen vertical para el ploteo

for n, ele in enumerate(elements):
    #Identifique los números de nodo para este elemento
    node_1 = ele[0] #Numero de nodo para el nodo 'local 1' (superior-derecho)
    node_2 = ele[1] #Numero de nodo para el nodo 'local 2' (superior-izquierdo)
    node_3 = ele[2] #Numero de nodo para el nodo 'local 3' (inferior-izquierdo)
    node_4 = ele[3] #Numero de nodo para el nodo 'local 4' (inferior-derecho)

    #Cree una matriz de coordenadas x e y para este elemento
    x = np.array([nodes[node_1-1,0], 
                    nodes[node_2-1,0],
                    nodes[node_3-1,0],
                    nodes[node_4-1,0]])

    y = np.array([nodes[node_1-1,1], 
                    nodes[node_2-1,1],
                    nodes[node_3-1,1],
                    nodes[node_4-1,1]])   

    #Plot del patch 2D para cada elemento
    axes.add_patch(patch.Polygon(xy=list(zip(x,y)), facecolor ='gray', alpha=0.1)) #Patch fill
    axes.add_patch(patch.Polygon(xy=list(zip(x,y)), fill=None, edgecolor='gray', alpha=0.1)) #Patch outline

    #Índices de matriz de rigidez primaria asociados con cada nodo
    i1x = 2*node_1-2 #índice para DoF horizontal para el nodo 1 (superior derecho)
    i1y = 2*node_1-1 #índice para DoF vertical para el nodo 1 (superior derecho)
    i2x = 2*node_2-2 #índice para DoF horizontal para el nodo 2 (superior izquierdo)
    i2y = 2*node_2-1 #índice para DoF vertical para el nodo 2 (superior izquierdo)
    i3x = 2*node_3-2 #índice para DoF horizontal para el nodo 3 (inferior izquierdo)
    i3y = 2*node_3-1 #índice para DoF vertical para el nodo 3 (inferior izquierdo)
    i4x = 2*node_4-2 #índice para DoF horizontal para el nodo 4 (inferior derecho)
    i4y = 2*node_4-1 #índice para DoF vertical para el nodo 4 (inferior derecho)

    xd = np.array([nodes[node_1-1,0] + UG[i1x,0]*dFac, 
                    nodes[node_2-1,0] + UG[i2x,0]*dFac,
                    nodes[node_3-1,0] + UG[i3x,0]*dFac,
                    nodes[node_4-1,0] + UG[i4x,0]*dFac])

    yd = np.array([nodes[node_1-1,1]+UG[i1y,0]*dFac, 
                    nodes[node_2-1,1]+UG[i2y,0]*dFac, 
                    nodes[node_3-1,1]+UG[i3y,0]*dFac, 
                    nodes[node_4-1,1]+UG[i4y,0]*dFac])  

    #Plot del patch 2D para cada elemento
    axes.add_patch(patch.Polygon(xy=list(zip(xd,yd)), facecolor ='red', alpha=0.3)) #Relleno del patch
    axes.add_patch(patch.Polygon(xy=list(zip(xd,yd)), fill=None, edgecolor='red', alpha=0.5)) #Contorno del patch

#Gestion interna  
maxX = nodes.max(0)[0]
maxY = nodes.max(0)[1]
minX = nodes.min(0)[0]
minY = nodes.min(0)[1]
axes.set_xlim([minX-x_margin,maxX+x_margin])
axes.set_ylim([minY-y_margin,maxY+y_margin])
axes.set_xlabel('Coordenada-X(m)')
axes.set_ylabel('Coordenada-Y(m)')
axes.set_title('Forma Deformada')

plt.savefig("deformada.png", bbox_inches='tight')


#Llamamos al widget interactivo   
# widgets.interact(plotDeflection, 
                #  Scale=(0,100,5))
# plt.show()
# plotDeflection(Scale=(0,100,5))

# %% [markdown]
# # 2. solución en Fenics

# %% [markdown]
# # 3. solución en SAP2000

# %%


# %% [markdown]
# ![image.png](attachment:image.png)


