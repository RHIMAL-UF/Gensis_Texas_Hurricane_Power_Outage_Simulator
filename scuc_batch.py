"""Solve independent SCUC windows on local CPUs and reuse certified windows after a restart."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import closing
from datetime import datetime, timezone
from functools import partial
from hashlib import sha256
from io import BytesIO
import multiprocessing
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd

from power_models import dispatch
from solver_backends import SOLVERS, solve_cplex

def _start_worker(grid):
    global _grid
    _grid = grid
    SOLVERS['cplex'] = partial(solve_cplex, threads=1)


def _solve_window(blocks, prior, duration):
    return dispatch(_grid,blocks,'scuc',prior,solver='cplex',duration_h=duration)


def _encode(result):
    buffer = BytesIO()
    shed, generation, on, trips = result
    np.savez_compressed(buffer,shed=shed,generation=generation,on=on,trips=trips)
    return buffer.getvalue()


def _decode(payload):
    with np.load(BytesIO(payload),allow_pickle=False) as values:
        return values['shed'],values['generation'],values['on'],int(values['trips'])


class BatchSCUC:
    def __init__(self, stack, grid, workers, checkpoint):
        import cplex
        if workers < 1:
            raise ValueError('SCUC workers must be positive.')
        self.pool = stack.enter_context(ProcessPoolExecutor(max_workers=workers,
            mp_context=multiprocessing.get_context('spawn'),initializer=_start_worker,initargs=(grid,)))
        self.db = None
        self.computed = self.reused = 0
        if checkpoint is None:
            return
        path = Path(checkpoint)
        path.parent.mkdir(parents=True,exist_ok=True)
        self.db = stack.enter_context(closing(sqlite3.connect(path,timeout=60)))
        self.db.execute('PRAGMA journal_mode=WAL')
        self.db.execute('CREATE TABLE IF NOT EXISTS settings (id INTEGER PRIMARY KEY CHECK (id=1), fingerprint TEXT NOT NULL)')
        self.db.execute('CREATE TABLE IF NOT EXISTS windows (key BLOB PRIMARY KEY, interval INTEGER NOT NULL, finished TEXT NOT NULL, result BLOB NOT NULL)')
        # A different grid, formulation or solver runtime requires a separate checkpoint.
        import scipy
        digest = sha256(repr(('base-case',cplex.__version__,np.__version__,pd.__version__,scipy.__version__)).encode())
        for name in ('scuc_batch.py','power_models.py','solver_backends.py','ensemble.py'):
            digest.update(Path(__file__).with_name(name).read_bytes())
        for frame in grid[:3]:
            digest.update(repr(list(zip(frame.columns,frame.dtypes.astype(str)))).encode())
            digest.update(pd.util.hash_pandas_object(frame,index=True).to_numpy().tobytes())
        for array in grid[3:]:
            digest.update(np.ascontiguousarray(array).tobytes())
        self.db.execute('INSERT OR IGNORE INTO settings VALUES (1,?)',(digest.hexdigest(),))
        if self.db.execute('SELECT fingerprint FROM settings WHERE id=1').fetchone() != (digest.hexdigest(),):
            raise ValueError('The SCUC checkpoint belongs to a different grid, solver or formulation. Choose another file.')
        self.db.commit()

    def evaluate(self, interval, window, unique, duration):
        context = sha256(repr((interval,duration,len(window))).encode())
        for load,_,_ in window:
            context.update(load.tobytes())
        futures, schedules = {}, {}
        for key,(blocks,prior) in unique.items():
            code = context.copy()
            for piece in key:
                code.update(len(piece).to_bytes(8,'little'))
                code.update(piece)
            digest = code.digest()
            row = self.db.execute('SELECT result FROM windows WHERE key=?',(digest,)).fetchone() if self.db else None
            if row:
                schedules[key] = _decode(row[0])
                self.reused += 1
            else:
                futures[self.pool.submit(_solve_window,blocks,prior,duration)] = (key,digest)
        if futures:
            print(f'Hour {duration*interval:g}: solving {len(futures)} distinct SCUC windows; '
                  f'{len(schedules)} restored from checkpoint.',flush=True)
        for future in as_completed(futures):
            key,digest = futures[future]
            result = future.result()
            if self.db:
                record = (digest,interval,datetime.now(timezone.utc).isoformat(),_encode(result))
                with self.db:
                    self.db.execute('INSERT OR IGNORE INTO windows VALUES (?,?,?,?)',record)
            schedules[key] = result
            self.computed += 1
        return schedules
