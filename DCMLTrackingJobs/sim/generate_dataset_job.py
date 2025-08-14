import os
import argparse
import importlib
import sys

def main():
    # Parse command line arguments
    parser = argparse.ArgumentParser(description="Generate simulation job scripts.")
    parser.add_argument('--module', type=str, default='single', help='Module name to use for generating job scripts.')
    parser.add_argument('--function', type=str, default='generate_sim_job', 
                       help='Function name in the module to call for generating jobs')
    parser.add_argument('--output_dir', type=str, default="dataset_job_dir", help='Base directory for train/validation/test')
    parser.add_argument('--total_event_number', type=int, default=1000000, help='Total number of events in the dataset')
    parser.add_argument('--dataset_division', type=float, nargs=3, default=[0.9, 0.05, 0.05], help='Division of dataset into train, validation, and test')
    parser.add_argument('--max_events_per_script', type=int, default=5000, help='Maximum events per script')
    parser.add_argument('--overwrite_all', action='store_true', help='Overwrite existing job option files')

    args = parser.parse_args()

    # Add the subdirectory to sys.path
    current_dir = os.path.dirname(os.path.abspath(__file__))
    module_dir= os.path.join(current_dir, args.module)

    if module_dir not in sys.path:
        sys.path.append(module_dir)


    # Dynamically import the specified module
    try:
        job_module = importlib.import_module(args.module)
        generate_job_function = getattr(job_module, args.function)
    except (ModuleNotFoundError, AttributeError) as e:
        print(f"Error: {e}")
        print(f"Ensure that the module '{args.module}' exists and contains the function '{args.function}'")
        exit(1)

    # List all available functions in the module
    print(f"Available functions in module '{args.module}':")
    for attr_name in dir(job_module):
        attr = getattr(job_module, attr_name)
        if callable(attr) and not attr_name.startswith("__"):
            print(attr_name)

    # Ensure output_dir is an absolute path
    if os.path.isabs(args.output_dir):
        base_output_dir = args.output_dir
    else:
        base_output_dir = os.path.join(current_dir, args.output_dir)
    
    os.makedirs(base_output_dir, exist_ok=True)
    # Check dataset_division
    dataset_division = args.dataset_division
    if len(dataset_division) > 3:
        print("Error: dataset_division must contain exactly three values for train, validation, and test(optional).")
        exit(1)
    if abs(sum(dataset_division) - 1) > 1e-6:
        print("Error: sum of the dataset_division values must be 1.")
        exit(1)

    # Check total_event_number and max_events_per_script
    max_events_per_script = args.max_events_per_script
    total_event_number = args.total_event_number
    if total_event_number <= 0 or max_events_per_script <= 0:
        print("Error: total_event_number and max_events_per_script must be positive integers.")
        exit(1)

    # Generate job option files for each particle and script
    generate_job_function(base_output_dir, total_event_number, dataset_division, max_events_per_script, args.overwrite_all)

    print("Job option files for train, validation, and test datasets generated successfully.")

if __name__ == "__main__":
    main()
