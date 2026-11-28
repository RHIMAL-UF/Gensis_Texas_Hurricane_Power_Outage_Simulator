"""Create empty flood and wind input sheets for the bundled Texas grid."""
import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, help='New directory for the two CSV files')
    parser.add_argument('--hours', type=int, default=192)
    parser.add_argument('--data',type=Path,default=Path(__file__).resolve().parent/'texas7k_data')
    args = parser.parse_args()
    if args.hours <= 0:
        parser.error('Choose a positive duration in whole hours.')
    if args.folder.exists():
        parser.error('Choose a new folder for the templates.')
    data = args.data
    specs = [('stations.csv', ['station_id'], 'flood.csv', 'depth_m', 1),
             ('lines.csv', ['from_bus','to_bus','circuit'], 'wind.csv', 'failure_probability', 3)]
    args.folder.mkdir(parents=True)
    for source, keys, name, value, step in specs:
        with (data/source).open(newline='') as stream:
            ids = [[row[key] for key in keys] for row in csv.DictReader(stream)]
        with (args.folder/name).open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['start_hour', *keys, value])
            for hour in range(0,args.hours,step):
                writer.writerows([hour, *key, ''] for key in ids)
    print(f'Created blank input sheets in {args.folder.resolve()}. Fill the last column before running.')


if __name__ == '__main__':
    main()
