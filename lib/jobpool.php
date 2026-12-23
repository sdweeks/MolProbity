<?php # (jEdit options) :folding=explicit:collapseFolds=1:
/*****************************************************************************
    Runs external validation programs side by side.

    Each program is an independent process that reads the model and writes its
    own output file, so they do not have to run one after another.
    The number that may run at once is set by MP_PARALLEL_JOBS in config.php.

    Usage:
        $pool = new MpJobPool();
        $pool->add('rama', cmdRamachandran($infile, $outfile));
        $pool->add('rota', cmdRotamer($infile, $outfile2));
        $pool->wait('rama');    // returns the exit code, like exec()
        $rama = loadRamachandran($outfile);

    Jobs are started in the order they are added, so add slow ones first.
*****************************************************************************/

#{{{ mpParallelJobs - how many external programs may run at once
############################################################################
/**
* MP_PARALLEL_JOBS, but never more than the number of processors
* (when that can be determined).
*/
function mpParallelJobs()
{
    static $jobs = null;
    if($jobs === null)
    {
        $jobs = max(1, (int) MP_PARALLEL_JOBS);
        if($jobs > 1)
        {
            // nproc on Linux; sysctl on Mac
            $cpus = (int) trim(shell_exec("nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null"));
            if($cpus > 0) $jobs = min($jobs, $cpus);
        }
    }
    return $jobs;
}
#}}}########################################################################

class MpJobPool
{
    //{{{ Properties
    private $limit;                 // max number of simultaneous processes
    private $queue   = array();     // name => array(command, name of prerequisite or null)
    private $running = array();     // name => process handle from proc_open()
    private $done    = array();     // name => exit code
    //}}}

    //{{{ __construct, __destruct
    function __construct($limit = null)
    {
        $this->limit = ($limit === null ? mpParallelJobs() : max(1, (int) $limit));
    }

    /** Don't leave programs running if the page or job stops early. */
    function __destruct()
    {
        $this->queue = array();
        foreach($this->running as $proc) proc_terminate($proc);
    }
    //}}}

    //{{{ add - queues a shell command, starting it if there is a free slot
    /**
    * $name     a unique label, used to wait for this job
    * $cmd      the shell command. It must redirect its own output to a file.
    * $after    the name of a job that must finish before this one can start
    */
    function add($name, $cmd, $after = null)
    {
        $this->queue[$name] = array($cmd, $after);
        $this->update();
    }
    //}}}

    //{{{ wait - blocks until the named job is finished; returns its exit code
    /**
    * Other jobs keep being started while we wait.
    */
    function wait($name)
    {
        // Something needs this now, so it goes ahead of everything else queued.
        // If it has a prerequisite, that has to go even further ahead.
        $next = $name;
        while($next !== null && isset($this->queue[$next]))
        {
            $job = $this->queue[$next];
            unset($this->queue[$next]);
            $this->queue = array($next => $job) + $this->queue;
            $next = $job[1];
        }

        while(true)
        {
            $this->update();
            if(isset($this->done[$name])) return $this->done[$name];
            if(!isset($this->queue[$name]) && !isset($this->running[$name]))
            {
                trigger_error("No such job: $name", E_USER_WARNING);
                return -1;
            }
            usleep(20000); // 0.02 sec
        }
    }
    //}}}

    //{{{ cancel - for a job whose output turned out not to be needed
    /**
    * Afterwards, the job is certain not to be using its files.
    */
    function cancel($name)
    {
        if(isset($this->queue[$name])) unset($this->queue[$name]);
        elseif(isset($this->running[$name])) $this->wait($name);
    }
    //}}}

    //{{{ update - collects finished jobs and starts queued ones
    private function update()
    {
        foreach($this->running as $name => $proc)
        {
            $status = proc_get_status($proc);
            if($status['running']) continue;
            // The exit code is only reported the first time we ask.
            $this->done[$name] = $status['exitcode'];
            unset($this->running[$name]);
            proc_close($proc);
        }

        foreach($this->queue as $name => $job)
        {
            if(count($this->running) >= $this->limit) break;
            list($cmd, $after) = $job;
            // Not ready until its prerequisite is finished (or cancelled)
            if($after !== null && (isset($this->queue[$after]) || isset($this->running[$after]))) continue;

            unset($this->queue[$name]);
            // stderr is inherited, so messages still reach the job's error log
            $io = array(0 => array('file', '/dev/null', 'r'), 1 => array('file', '/dev/null', 'w'));
            $pipes = array();
            $proc = proc_open($cmd, $io, $pipes);
            if(is_resource($proc))  $this->running[$name] = $proc;
            else                    $this->done[$name] = -1;
        }
    }
    //}}}
}
?>
