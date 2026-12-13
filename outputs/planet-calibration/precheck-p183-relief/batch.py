"""Distribute one start and date per worker. Run after the histories."""
from concurrent.futures import ProcessPoolExecutor
from read import AGES,NAMES,evaluate


def one(job):
    name,age = job
    evaluate(name,[age])


if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(one,[(n,t) for t in AGES for n in NAMES]))
