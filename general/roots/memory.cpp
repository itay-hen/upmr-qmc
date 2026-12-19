// Linux. Use a small launcher to avoid the high-water mark of Python at fork.
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#include <cstdio>
int main(int argc,char**argv) {
    pid_t pid=fork();
    if(pid<0)return 1;
    if(!pid){
        if(!freopen("/dev/null","w",stdout))_exit(1);
        execv(argv[1],argv+1);
        _exit(2);
    }
    rusage usage{};int rc=0;
    if(wait4(pid,&rc,0,&usage)!=pid || rc)return 1;
    printf("%ld\n",usage.ru_maxrss);
}
