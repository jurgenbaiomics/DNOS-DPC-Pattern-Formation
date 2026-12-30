import numpy as np
import os
import shutil
import random
import argparse

def simulate_pattern(Da, Db, alpha, beta, width=50, steps=5000, model='FHN'):
    # Define the laplacian function for 2D diffusion
    def laplacian2D(a, dx):
        return (
            -4 * a
            + np.roll(a, 1, axis=0)
            + np.roll(a, -1, axis=0)
            + np.roll(a, 1, axis=1)
            + np.roll(a, -1, axis=1)
        ) / (dx ** 2)

    # Random initial state generator
    def random_initialiser(shape):
        return (
            np.random.normal(loc=0, scale=0.5, size=shape),
            np.random.normal(loc=0, scale=0.5, size=shape)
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

    def Ra(a, b, alpha, beta, model):
        if model=='FHN':
            result = a - a ** 3 - b + alpha
        else:
            result = -a*b*b + alpha*(1-a)
        return result

    def Rb(a, b, alpha, beta, model):
        if model=='FHN':
            result = (a - b) * beta
        else:
            result = a*b*b - (alpha+beta)*b
        return result

    if model=='FHN':
        dx, dt = 1, 0.001
        a, b = random_initialiser((width, width))
    else:
        dx, dt = 1, 1
        a, b = gs_initialiser((width, width))

    # Update function
    for _ in range(steps):
        La = laplacian2D(a, dx)
        Lb = laplacian2D(b, dx)

        delta_a = dt * (Da * La + Ra(a, b, alpha, beta, model))
        delta_b = dt * (Db * Lb + Rb(a, b, alpha, beta, model))

        a += delta_a
        b += delta_b

    return a, b

# Main Simulation Function
def main(width, model, paramb, parame, init, steps, dstep):
    root = r"E:\UCL Research\python\Param_PDE_" + model
    param = paramb.replace(",","_") + '_' + parame.replace(",","_") + '_' + str(width) + '_' + str(steps) + '_' + init + '_' + str(dstep)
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

                        dx = 1
                        dt = 0.001

                        a, b = simulate_pattern(Da, Db, alpha, beta, width, steps, model='FHN')

                        # Saving the final state
                        np.savetxt(os.path.join(root, param, "states", "field_a", f"output_{Da}_{Db}_{alpha}_{beta}.csv"), a, delimiter=',')
                        np.savetxt(os.path.join(root, param, "states", "field_b", f"output_{Da}_{Db}_{alpha}_{beta}.csv"), b, delimiter=',')

                        print(f"Step {st}, Da: {Da}, Db: {Db}, Alpha: {alpha}, Beta: {beta}")
                        st += 1

###########################################################################################################################################################################
# python PDE_FHN_TuringPattern_param_V3.py --width 50 --model 'FHN' --paramb '1, 1, -0.1, 0' --parame '50, 100, 0.1, 50' --init 'u' --steps 100 --dstep 20
###########################################################################################################################################################################
if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=True)
    parser.add_argument('--width', type=int, action='store', default=100, dest='width')
    parser.add_argument('--model', type=str, action='store', default='FHN', dest='model')
    parser.add_argument('--paramb', type=str, action='store', default='1, 100, -0.005, 10', dest='paramb')
    parser.add_argument('--parame', type=str, action='store', default='1, 100, -0.005, 10', dest='parame')
    parser.add_argument('--init', type=str, action='store', default='u', dest='init')
    parser.add_argument('--steps', type=int, action='store', default='100', dest='steps')
    parser.add_argument('--dstep', type=int, action='store', default='10', dest='dstep')

    args = parser.parse_args()

    main(args.width, args.model, args.paramb, args.parame, args.init, args.steps, args.dstep)
