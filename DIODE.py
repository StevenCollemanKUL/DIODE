import math
import matplotlib.pyplot as plt
import numpy as np
import matplotlib.lines as mlines
from mpl_toolkits.mplot3d import proj3d

# Font-instellingen voor grotere tekst
plt.rcParams.update({
    'font.size': 16,          # Standaard lettergrootte
    'axes.labelsize': 25,     # Grootte van de as-labels
    'axes.titlesize': 20,     # Grootte van de grafiektitel
    'xtick.labelsize': 10,    # Grootte van de getallen op de x-as
    'ytick.labelsize': 10,    # Grootte van de getallen op de y-as
    'legend.fontsize': 25     # Grootte van de tekst in de legenda
})

def compute_IO(OX, OY, r, w, C1, Cp, Cq, Dmax):
    strat1 = Dmax*OX*OY*(2*r*C1+w*Cq)
    strat2 = OY*(r*C1*(2*OX+Dmax-1)+Dmax*w*Cq*OX)
    strat3 = []
    for T in range(2,Dmax):
        G = math.ceil(Dmax/T)
        strat3.append(OY*(G*r*C1*(2*OX+T-1)+Dmax*w*Cq*OX))
    strat4 = OX*OY*(r*C1*(1+Dmax)+w*Cp+Dmax*(r*Cp+w*Cq))
    strat5 = OY*(OX*(r*C1+w*Cp+r*Cp+Dmax*w*Cq)+r*C1*(OX+Dmax-1))
    strat6 = []
    for T in range(2,Dmax):
        G = math.ceil(Dmax/T)
        strat6.append(OY*(OX*(r*C1+w*Cp+G*(r*Cp+T*w*Cq))+G*r*C1*(OX+T-1)))
    strat7 = OY*((r*C1+w*Cp)*(OX+Dmax-1)+Dmax*OX*(r*C1+r*Cp+w*Cq))
    strat8 = OY*((r*C1+w*Cp+r*Cp)*(OX+Dmax-1)+OX*(r*C1+Dmax*w*Cq))
    strat9 = []
    for T in range(2,Dmax):
        G = math.ceil(Dmax/T)
        strat9.append(OY*((r*C1+w*Cp)*(OX+Dmax-1)+OX*(G*r*C1+Dmax*w*Cq)+G*r*Cp*(OX+T-1)))
    strat10 = OY*(OX*(r*C1+w*Cp+2*Dmax*r*Cp+Dmax*w*Cq)+(r*C1+w*Cp)*(OX+Dmax-1))
    strat11 = OY*(OX*(r*C1+w*Cp+r*Cp+Dmax*w*Cq)+(r*C1+w*Cp+r*Cp)*(OX+Dmax-1))
    strat12 = []
    for T in range(2,Dmax):
        G = math.ceil(Dmax/T)
        strat12.append(OY*(OX*(r*C1+w*Cp+G*r*Cp+Dmax*w*Cq)+(r*C1+w*Cp)*(OX+Dmax-1)+G*r*Cp*(OX+T-1)))
    return [strat1, strat2, strat3, strat4, strat5, strat6, strat7, strat8, strat9, strat10, strat11, strat12]

def compute_memory(OX, Cp, Dmax, Wa, Wb, Fa, Fb):
    strat1 = Wb+Wa+OX*(2*Fb+2*Cp+Fa)
    strat2 = Wb+Wa+OX*(Fb+Cp+Dmax*Fa)+(OX+Dmax-1)*(Fb+Cp)
    strat3 = []
    for T in range(2,Dmax):
        strat3.append(Wb+Wa+OX*(Fb+Cp+T*Fa)+(OX+T-1)*(Fb+Cp))
    strat4 = Wb+Wa+OX*(Fb+2*Cp+Fa)
    strat5 = Wb+Wa+OX*(Cp+Dmax*Fa)+(OX+Dmax-1)*(Fb+Cp)
    strat6 = []
    for T in range(2,Dmax):
        strat6.append(Wb+Wa+OX*(Cp+T*Fa)+(OX+T-1)*(Fb+Cp))
    strat7 = max(Wb+Fb*(OX+Dmax-1),Wb+Wa+OX*(Fb+2*Cp+Fa))
    strat8 = max(Wb+Fb*(OX+Dmax-1),Wb+Wa+OX*(Fb+Cp+Dmax*Fa)+Cp*(OX+Dmax-1))
    strat9 = []
    for T in range(2,Dmax):
        strat9.append(max(Wb+Fb*(OX+Dmax-1),Wb+Wa+OX*(Fb+Cp+T*Fa)+Cp*(OX+T-1)))
    strat10 = max(Wb+Fb*(OX+Dmax-1),Wa+OX*(2*Cp+Fa))
    strat11 = max(Wb+Fb*(OX+Dmax-1),Wa+Cp*OX+(OX+Dmax-1)*Cp+Dmax*Fa*OX)
    strat12 = []
    for T in range(2,Dmax):
        strat12.append(max(Wb+Fb*(OX+Dmax-1),Wa+Cp*OX+(OX+T-1)*Cp+T*Fa*OX))
    return [strat1, strat2, strat3, strat4, strat5, strat6, strat7, strat8, strat9, strat10, strat11, strat12]

def compute_latency(OX, Dmax, La, Lb):
    strat1 = Dmax*OX*(2*Lb+La)
    strat2 = Lb*(2*OX+Dmax-1)+Dmax*OX*La
    strat3 = []
    for T in range(2,Dmax):
        G = math.ceil(Dmax/T)
        strat3.append(G*(Lb*(2*OX+T-1)+T*OX*La))
    strat4 = OX*(Lb*(Dmax+1)+Dmax*La)
    strat5 = Lb*(2*OX+Dmax-1)+Dmax*OX*La
    strat6 = []
    for T in range(2,Dmax):
        G = math.ceil(Dmax/T)
        strat6.append(Lb*(OX+G*(OX+T-1))+Dmax*OX*La)
    strat7 = Lb*(OX*(1+Dmax)+Dmax-1)+Dmax*OX*La
    strat8 = Lb*(2*OX+Dmax-1)+Dmax*OX*La
    strat9 = []
    for T in range(2,Dmax):
        G = math.ceil(Dmax/T)
        strat9.append(Lb*(OX*(1+G)+Dmax-1)+Dmax*OX*La)
    strat10 = Lb*(2*OX+Dmax-1)+Dmax*OX*La
    strat11 = Lb*(2*OX+Dmax-1)+Dmax*OX*La
    strat12 = []
    for T in range(2,Dmax):
        G = math.ceil(Dmax/T)
        strat12.append(Lb*(2*OX+Dmax-1)+Dmax*OX*La)
    return [strat1, strat2, strat3, strat4, strat5, strat6, strat7, strat8, strat9, strat10, strat11, strat12]

def flatten_list(input_list):
    result = []
    for item in input_list:
        if isinstance(item, list):
            result.extend(flatten_list(item))
        else:
            result.append(item)
    return result

def find_pareto_front(all_results):
    """Finds the Pareto-optimal front based on rows 2, 3, and 4

    of a [5, N] array, and returns a [5, M] array containing
    only the optimal columns.
    """
    # Extract the bottom 3 rows (indices 2, 3, and 4)
    # Transpose to shape (N, 3) so each row represents a point in 3D objective space
    points = all_results[2:5, :].T
    n_columns = points.shape[0]

    pareto_indices = []

    for i in range(n_columns):
        current_point = points[i]
        is_pareto = True

        for j in range(n_columns):
            if i == j:
                continue

            other_point = points[j]

            # Check if 'other_point' dominates 'current_point'.
            # (Domination means: better or equal in all objectives, and strictly better in at least one).
            if np.all(other_point <= current_point) and np.any(
                other_point < current_point
            ):
                is_pareto = False
                break  # Dominated, so it's not Pareto-optimal; stop checking for this point

        if is_pareto:
            pareto_indices.append(i)

    # Filter the original [5, N] array to keep only the optimal columns (resulting in [5, M])
    return all_results[:, pareto_indices]

def find_pareto_front_IO_memory(all_results):
    points = all_results[2:4, :].T
    n_columns = points.shape[0]

    pareto_indices = []

    for i in range(n_columns):
        current_point = points[i]
        is_pareto = True

        for j in range(n_columns):
            if i == j:
                continue

            other_point = points[j]
            if np.all(other_point <= current_point) and np.any(
                other_point < current_point
            ):
                is_pareto = False
                break  

        if is_pareto:
            pareto_indices.append(i)
    return all_results[:, pareto_indices]

def find_pareto_front_memory_latency(all_results):
    points = all_results[3:45, :].T
    n_columns = points.shape[0]

    pareto_indices = []

    for i in range(n_columns):
        current_point = points[i]
        is_pareto = True

        for j in range(n_columns):
            if i == j:
                continue

            other_point = points[j]
            if np.all(other_point <= current_point) and np.any(
                other_point < current_point
            ):
                is_pareto = False
                break  

        if is_pareto:
            pareto_indices.append(i)
    return all_results[:, pareto_indices]

def find_pareto_front_IO_latency(all_results):
    points = all_results[[2,4], :].T
    n_columns = points.shape[0]

    pareto_indices = []

    for i in range(n_columns):
        current_point = points[i]
        is_pareto = True

        for j in range(n_columns):
            if i == j:
                continue

            other_point = points[j]
            if np.all(other_point <= current_point) and np.any(
                other_point < current_point
            ):
                is_pareto = False
                break  

        if is_pareto:
            pareto_indices.append(i)
    return all_results[:, pareto_indices]

def compute_optimal_schedulings(listC,listF,P,Q,OX,OY,r,w,N,Dmax):
    Wb = sum(listC[i] * listC[i + 1] * (listF[i] ** 2) for i in range(P - 1))
    Wa = sum(listC[i] * listC[i + 1] * (listF[i] ** 2) for i in range(P, Q - 1))

    Fa = sum(listC[i] * listF[i] for i in range(P - 1))
    Fb = sum(listC[i] * listF[i] for i in range(P, Q - 1))

    Lb = sum(
      OY
      * math.ceil(listC[i] / N)
      * math.ceil(listC[i + 1] / N)
      * (listF[i] ** 2)
      for i in range(P - 1)
    )
    La = sum(
      OY
      * math.ceil(listC[i] / N)
      * math.ceil(listC[i + 1] / N)
      * (listF[i] ** 2)
      for i in range(P, Q - 1)
    )

    all_IO = flatten_list(compute_IO(OX, OY, r, w, listC[0], listC[P-1], listC[Q-1], Dmax))
    all_memory = flatten_list(compute_memory(OX, listC[P-1], Dmax, Wa, Wb, Fa, Fb))
    all_latency = flatten_list(compute_latency(OX, Dmax, La, Lb))

    all_results = np.zeros((5,8+4*(Dmax-2)))
    all_results[2,:] = all_IO
    all_results[3,:] = all_memory
    all_results[4,:] = all_latency
    all_results[0,:] = [1, 2, *(3 for _ in range(Dmax-2)), 4, 5, *(6 for _ in range(Dmax-2)), 7, 8, *(9 for _ in range(Dmax-2)), 10, 11, *(12 for _ in range(Dmax-2))]
    all_results[1,:] = [0, 0, *range(2,Dmax), 0, 0, *range(2,Dmax), 0, 0, *range(2,Dmax), 0, 0, *range(2,Dmax)]

    all_pareto_results = find_pareto_front(all_results)
    all_pareto_results_IOmem = find_pareto_front_IO_memory(all_results)
    all_pareto_results_memlat = find_pareto_front_memory_latency(all_results)
    all_pareto_results_IOlat = find_pareto_front_IO_latency(all_results)

    return all_pareto_results, all_pareto_results_IOmem, all_pareto_results_memlat, all_pareto_results_IOlat

def DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, filename):
    color_map = {1: 'red', 2: 'red', 3: 'red', 4: 'green', 5: 'green', 6: 'green', 7: 'blue', 8: 'blue', 9: 'blue', 10: 'black', 11: 'black', 12: 'black'}
    marker_map = {1: 'x', 2: '^', 3: 'o', 4: 'x', 5: '^', 6: 'o', 7: 'x', 8: '^', 9: 'o', 10: 'x', 11: '^', 12: 'o'}
    results = compute_optimal_schedulings(listC,listF,P,Q,OX,OY,r,w,N,Dmax)
    all = results[0]
    IOmem = results[1]
    memlat = results[2]
    IOlat = results[3]

    # ==========================================
    # FIGURE 1: 3D Pareto Optimalities Plot
    # ==========================================
    type_scheduling = all[0,:]
    IO = all[2,:]
    memory = all[3,:]
    latency = all[4,:]
    
    fig1 = plt.figure(figsize=(10, 12))
    ax1 = fig1.add_subplot(projection='3d')

    for i in range(len(type_scheduling)):
        t_val = int(type_scheduling[i])
        col = color_map.get(t_val, 'gray')
        mrk = marker_map.get(t_val, 'o')

        # Plot each point individually to assign specific properties and handle tooltips
        marker_size = 250 if mrk in ['x', '^'] else 50
        sc = ax1.scatter(IO[i], memory[i], latency[i], c=col, marker=mrk, s=marker_size, alpha=0.8)

    # Set axis labels and title for Figure 1
    ax1.set_xlabel('IO')
    ax1.set_ylabel('Memory')
    ax1.set_zlabel('Latency')

    # Create a clean legend for Figure 1 (Colors and Markers)
    legend_handles = [
        mlines.Line2D([],[],color='red',marker='o',linestyle='None',markersize=20,label='No precomputation'),
        mlines.Line2D([],[],color='green',marker='o',linestyle='None',markersize=20,label='Left precomputation'),
        mlines.Line2D([],[],color='blue',marker='o',linestyle='None',markersize=20,label='Right precomputation'),
        mlines.Line2D([],[],color='black',marker='o',linestyle='None',markersize=20,label='Both precomputation'),
        mlines.Line2D([],[],color='gray',marker='x',linestyle='None',markersize=20,label='Per-disparity'),
        mlines.Line2D([],[],color='gray',marker='^',linestyle='None',markersize=20,label='Full-batch'),
        mlines.Line2D([],[],color='gray',marker='o',linestyle='None',markersize=20,label='Tiled'),
    ]
    fig1.legend(handles=legend_handles, loc='lower center', bbox_to_anchor=(0.5, 0.04), ncol=2, frameon=True)
    ax1.set_position([0.1, 0.35, 0.8, 0.58])
    output_filename = filename+'3Dpareto.png'
    fig1.savefig(output_filename, dpi=150,bbox_inches='tight')
    plt.close(fig1)

    # ==========================================
    # FIGURE 2: 2D Projections (3 Subplots)
    # ==========================================
    fig, axes = plt.subplots(2, 2, figsize=(14, 12))
    
    type_scheduling = IOmem[0,:]
    IO = IOmem[2,:]
    memory = IOmem[3,:]
    latency = IOmem[4,:]
    
    ax_lb = axes[0, 0]
    for i in range(len(type_scheduling)):
        t_val = int(type_scheduling[i])
        col = color_map.get(t_val, 'gray')
        mrk = marker_map.get(t_val, 'o')
        marker_size = 250 if mrk in ['x', '^'] else 50
        ax_lb.scatter(IO[i], memory[i], c=col, marker=mrk, s=marker_size, alpha=0.8)
    ax_lb.set_xlabel('IO')
    ax_lb.set_ylabel('Memory')
    ax_lb.set_xscale('log')
    ax_lb.set_yscale('log')
    ax_lb.set_title('IO vs Memory')

    type_scheduling = memlat[0,:]
    IO = memlat[2,:]
    memory = memlat[3,:]
    latency = memlat[4,:]
    
    ax_rb = axes[0, 1]
    for i in range(len(type_scheduling)):
        t_val = int(type_scheduling[i])
        col = color_map.get(t_val, 'gray')
        mrk = marker_map.get(t_val, 'o')
        marker_size = 250 if mrk in ['x', '^'] else 50
        ax_rb.scatter(memory[i], latency[i], c=col, marker=mrk, s=marker_size, alpha=0.8)
    ax_rb.set_xlabel('Memory')
    ax_rb.set_ylabel('Latency')
    ax_lb.set_xscale('log')
    ax_lb.set_yscale('log')
    ax_rb.set_title('Memory vs Latency')

    type_scheduling = IOlat[0,:]
    IO = IOlat[2,:]
    memory = IOlat[3,:]
    latency = IOlat[4,:]
    
    ax_lo = axes[1, 0]
    for i in range(len(type_scheduling)):
        t_val = int(type_scheduling[i])
        col = color_map.get(t_val, 'gray')
        mrk = marker_map.get(t_val, 'o')
        marker_size = 250 if mrk in ['x', '^'] else 50
        ax_lo.scatter(IO[i], latency[i], c=col, marker=mrk, s=marker_size, alpha=0.8)
    ax_lo.set_xlabel('IO')
    ax_lo.set_ylabel('Latency')
    ax_lb.set_xscale('log')
    ax_lb.set_yscale('log')
    ax_lo.set_title('IO vs Latency')

    ax_ro = axes[1, 1]
    ax_ro.axis('off') 

    legend_handles = [
        mlines.Line2D([],[],color='red',marker='o',linestyle='None',markersize=20,label='No precomputation'),
        mlines.Line2D([],[],color='green',marker='o',linestyle='None',markersize=20,label='Left precomputation'),
        mlines.Line2D([],[],color='blue',marker='o',linestyle='None',markersize=20,label='Right precomputation'),
        mlines.Line2D([],[],color='black',marker='o',linestyle='None',markersize=20,label='Both precomputation'),
        mlines.Line2D([],[],color='gray',marker='x',linestyle='None',markersize=20,label='Per-disparity'),
        mlines.Line2D([],[],color='gray',marker='^',linestyle='None',markersize=20,label='Full-batch'),
        mlines.Line2D([],[],color='gray',marker='o',linestyle='None',markersize=20,label='Tiled'),
    ]

    ax_ro.legend(handles=legend_handles, loc='center', frameon=True, fontsize=20)

    plt.tight_layout()
    output_filename = filename+'2Dpareto.png'
    fig.savefig(output_filename, dpi=150, bbox_inches='tight')
    plt.close(fig)

listC = [1,32,32,200,200,400,300,300,300,2]
listF = [5,5,1,1,0,1,1,1,1,0]
P = 5
Q = 10
OX = 1014
OY = 375
r = 1
w = 1
N = 32
Dmax = 228
DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'KITTIAccurateZbontar')

#N = 8
#DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'N8')

#N = 128
#DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'N128')

#N = 32
Dmax = 10
DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'D10')

#Dmax = 1000
#DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'D1000')

Dmax = 3000
DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'D3000')

#Dmax = 228
#listC = [3,8,8,8,8,8,1]
#DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'C8')

#listC = [3,512,512,512,512,512,1]
#DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'C512')

#listC = [3,64,64,64,64,64,1]
#listF = [1,1,1,0,1,1,0]
#DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'F1')

#listF = [7,7,7,0,7,7,0]
#DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'F7')

listC = [1,64,64,64,64,64,64,64,64,64,64,64,64,2]
listF = [3,3,3,3,3,3,3,3,3,3,0,3,3,0]
P = 11
Q = 14
DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'muchlayersbeforemerge')

listF = [3,3,0,3,3,3,3,3,3,3,3,3,3,0]
P = 3
Q = 14
DIODE(listC, listF, P, Q, OX, OY, r, w, N, Dmax, 'muchlayersaftermerge')