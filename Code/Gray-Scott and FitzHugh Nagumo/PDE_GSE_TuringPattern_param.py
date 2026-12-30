import numpy as np
import matplotlib.pyplot as plt
import os
import shutil
import random
import time
from numba import jit
import argparse

# Initializer Functions
def om_initialiser(shape):
    return (
        np.random.normal(loc=0, scale=0.05, size=shape),
        np.random.normal(loc=0, scale=0.05, size=shape)
    )

def random_initialiser_uni(shape):
    return (
        np.random.uniform(0, 1, size=shape),
        np.random.uniform(0, 1, size=shape)
    )

def gs_initialiser(shape):
    a = np.ones(shape)
    b = np.zeros(shape)
    centre = int(shape[0] / 2)
    delta = int(0.1*shape[0])

    a[centre-delta:centre+delta,centre-delta:centre+delta] = 0.5
    b[centre-delta:centre+delta,centre-delta:centre+delta] = 0.25

    a += np.random.normal(scale=0.05, size=shape)
    b += np.random.normal(scale=0.05, size=shape)

    return a, b

# Laplacian Calculation
@jit(nopython=True)
def laplacian2D(a, dx):
    rows, cols = a.shape
    shifted_up = np.zeros_like(a)
    shifted_down = np.zeros_like(a)
    shifted_left = np.zeros_like(a)
    shifted_right = np.zeros_like(a)

    shifted_up[1:, :] = a[:-1, :]  # Shift everything up
    shifted_down[:-1, :] = a[1:, :]  # Shift everything down
    shifted_left[:, 1:] = a[:, :-1]  # Shift everything left
    shifted_right[:, :-1] = a[:, 1:]  # Shift everything right

    # Handle the edges (you might need to adjust this depending on your boundary conditions)
    shifted_up[0, :] = a[-1, :]
    shifted_down[-1, :] = a[0, :]
    shifted_left[:, 0] = a[:, -1]
    shifted_right[:, -1] = a[:, 0]

    return (-4 * a + shifted_up + shifted_down + shifted_left + shifted_right) / (dx ** 2)

# State Update
@jit(nopython=True)
def update(a, b, Da, Db, alpha, beta, gamma, dt, dx, steps):
    for _ in range(steps):
        La = laplacian2D(a, dx)
        Lb = laplacian2D(b, dx)

        Ra = -a*b*b + alpha*(1-a)
        Rb = a*b*b - (alpha+beta)*b

        delta_a = dt * (Da * La + Ra)
        delta_b = dt * (Db * Lb + Rb)

        a += delta_a
        b += delta_b

    return a, b

# Drawing Function
def draw(a, b, t):
    fig, ax = plt.subplots(nrows=1, ncols=2, figsize=(12, 6))
    ax[0].imshow(a, cmap='jet')
    ax[1].imshow(b, cmap='brg')

    ax[0].grid(False)
    ax[1].grid(False)

    ax[0].set_title("A, t = {:.2f}".format(t))
    ax[1].set_title("B, t = {:.2f}".format(t))

    plt.show()

# Main Simulation Function
def main(width, model, paramb, parame, init, steps, dstep):
    root = r"C:\UCL Research\python\Param_PDE_" + model
    param = paramb.replace(",","_") + '_' + str(width) + '_' + str(steps) + '_' + init+ '_' + str(dstep)
    #images = []

    if not os.path.exists(root):
        os.makedirs(root)

    for locus in (['images', 'states']):
        path = os.path.join(root, param, locus, "field_a")
        if not os.path.exists(path):
            os.makedirs(path)
        else:
            shutil.rmtree(path)
            os.makedirs(path)

        path = os.path.join(root, param, locus, "field_b")
        if not os.path.exists(path):
            os.makedirs(path)
        else:
            shutil.rmtree(path)
            os.makedirs(path)

    # Running the simulation
    Da1, Db1, alpha1, beta1 = np.fromstring(paramb, dtype=float, sep=',')
    Da2, Db2, alpha2, beta2 = np.fromstring(parame, dtype=float, sep=',')

    st = 1
    for i in range(dstep):
        for j in range(dstep):
            for k in range(dstep):
                for l in range(dstep):
                    Da = Da1 + i * (Da2 - Da1) / dstep
                    Db = Db1 + j * (Db2 - Db1) / dstep
                    alpha = alpha1 + k * (alpha2 - alpha1) / dstep
                    beta = beta1 + l * (beta2 - beta1) / dstep
                    gamma = 0

                    dx = 1
                    dt = 1
                    a, b = gs_initialiser((width, width))

                    for step in range(steps):
                        a, b = update(a, b, Da, Db, alpha, beta, gamma, dt, dx, steps)

                    # Saving the final state
                    #plt.imsave(os.path.join(root, param, "images", "field_a", f"output_{Da}_{Db}_{alpha}_{beta}.png"), a, cmap='jet')
                    np.savetxt(os.path.join(root, param, "states", "field_a", f"output_{Da}_{Db}_{alpha}_{beta}.csv"), a, delimiter=',')
                    np.savetxt(os.path.join(root, param, "states", "field_b", f"output_{Da}_{Db}_{alpha}_{beta}.csv"), b, delimiter=',')

                    print(f"Step {st}, Da: {Da}, Db: {Db}, Alpha: {alpha}, Beta: {beta}")
                    st += 1
                    
###################################################################################################################################################################
# python PDE_GSE_TuringPattern_param.py --width 50 --model 'GSE' --paramb '0.1, 0.01, 0.0, 0.0' --parame '0.2, 0.1, 0.1, 0.1' --init 'u' --steps 200 --dstep 20
###################################################################################################################################################################
if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=True)
    parser.add_argument('--width', type=int, action='store', default=100, dest='width')
    parser.add_argument('--model', type=str, action='store', default='GSE', dest='model')
    parser.add_argument('--paramb', type=str, action='store', default='1, 100, -0.005, 10', dest='paramb')
    parser.add_argument('--parame', type=str, action='store', default='1, 100, -0.005, 10', dest='parame')
    parser.add_argument('--init', type=str, action='store', default='u', dest='init')
    parser.add_argument('--steps', type=int, action='store', default='100', dest='steps')
    parser.add_argument('--dstep', type=int, action='store', default='10', dest='dstep')

    args = parser.parse_args()

    main(args.width, args.model, args.paramb, args.parame, args.init, args.steps, args.dstep)
