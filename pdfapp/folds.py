"""Evaluate independent training folds in isolated native-engine processes."""
import multiprocessing
import os
import signal
from .common import InputError


def _worker(pipe, run, keys, data, seed):
    try:
        answer=run(keys,data,seed)
        # Only the curve and summary are consumed, never the training STRU.
        pipe.send(({k:answer[k] for k in ("summary","initial_cell","curves")},None))
    except InputError as exc:
        pipe.send((None,(exc.code,exc.message)))
    except Exception:
        import traceback
        traceback.print_exc()
        pipe.send((None,("training_failed","分段拟合工作进程未能完成。")))
    finally:
        pipe.close()


def independent(run,keys,data,folds,seeds,parallel):
    if not (parallel and folds and os.name=='posix' and os.getpgrp()==os.getpid()):
        yield run(keys,data,seeds[0])
        for j,(x,_,_) in enumerate(folds):
            yield run(keys,x,seeds[j+1])
        return
    # Run only inside the single-threaded, group-isolated candidate process.
    # Inputs are inherited read-only. Receive and accumulate in original order.
    children=[]
    ctx=multiprocessing.get_context('fork')
    try:
        for j,(x,_,_) in enumerate(folds):
            rd,wr=ctx.Pipe(False)
            child=ctx.Process(target=_worker,args=(wr,run,keys,x,seeds[j+1]))
            child.start()
            wr.close()
            children.append((rd,child))
        yield run(keys,data,seeds[0])
        for rd,child in children:
            try:
                out,err=rd.recv()
            except EOFError as exc:
                raise InputError('training_exit','分段拟合未正常退出。') from exc
            if err:raise InputError(*err)
            yield out
    finally:
        for rd,child in children:
            rd.close()
            if child.is_alive(): child.kill()
            child.join()
