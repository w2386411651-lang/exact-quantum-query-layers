from discover import find
from exhaust import run
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run(make=find)
