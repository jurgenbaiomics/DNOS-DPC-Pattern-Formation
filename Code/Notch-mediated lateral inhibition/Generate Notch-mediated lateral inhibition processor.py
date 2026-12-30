import multiprocessing
import subprocess
import argparse

def run_script(script_path, instance, num_instances, num_samples, num_iter, grid_size, param_bins, state_bins, config_file):
    # Run the script with the specified parameters
    subprocess.run(['python', script_path,
                    '--instance', str(instance),
                    '--num_instances', str(num_instances),
                    '--num_samples', str(num_samples),
                    '--num_iter', str(num_iter),
                    '--grid_size', str(grid_size),
                    '--param_bins', str(param_bins),
                    '--state_bins', str(state_bins),
                    '--config_file', str(config_file)
                    ])

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--num_instances', type=int, default=4, help='Number of instances')
    parser.add_argument('--num_samples', type=int, default=100, help='Number of samples')
    parser.add_argument('--num_iter', type=int, default=100, help='Number of iterations')
    parser.add_argument('--grid_size', type=int, default=10, help='Grid size')
    parser.add_argument('--param_bins', type=int, action='store', default=10, dest='param_bins')
    parser.add_argument('--state_bins', type=int, action='store', default=10, dest='state_bins')
    parser.add_argument('--config_file', type=str, action='store', default='config.ini', dest='config_file')
    args = parser.parse_args()

    processes = []
    scripts = [
        r'C:\GitHub\UCL-Research\python/Generate Notch-mediated lateral inhibition data V4.py'
    ]

    for instance in range(1, args.num_instances + 1):
        p = multiprocessing.Process(target=run_script, args=(scripts[0], instance, args.num_instances, args.num_samples, args.num_iter, args.grid_size, args.param_bins, args.state_bins, args.config_file))
        p.start()
        processes.append(p)

    for p in processes:
        p.join()
