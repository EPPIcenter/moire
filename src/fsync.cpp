#include <Rcpp.h>

#include <cerrno>
#include <cstring>
#include <string>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#include <sys/stat.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

// [[Rcpp::export]]
void fsync_path(std::string path)
{
    if (path.empty())
    {
        Rcpp::stop("fsync_path: path must be non-empty");
    }

#ifdef _WIN32
    // Windows CRT _stat() returns ENOENT on non-root directories with a
    // trailing path separator.
    while (path.size() > 1 && (path.back() == '/' || path.back() == '\\'))
    {
        if (path.size() == 3 && path[1] == ':')
        {
            break;
        }
        path.pop_back();
    }
    struct _stat st;
    if (::_stat(path.c_str(), &st) != 0)
    {
        Rcpp::stop("fsync_path: cannot stat '%s': %s", path.c_str(),
                   std::strerror(errno));
    }
    if ((st.st_mode & _S_IFDIR) != 0)
    {
        return;
    }
    int fd = ::_open(path.c_str(), _O_RDWR | _O_BINARY);
    if (fd < 0)
    {
        Rcpp::stop("fsync_path: cannot open '%s': %s", path.c_str(),
                   std::strerror(errno));
    }
    int rc = ::_commit(fd);
    int err = errno;
    ::_close(fd);
    if (rc != 0)
    {
        Rcpp::stop("fsync_path: _commit failed for '%s': %s", path.c_str(),
                   std::strerror(err));
    }
#else
    struct stat st;
    if (::stat(path.c_str(), &st) != 0)
    {
        Rcpp::stop("fsync_path: cannot stat '%s': %s", path.c_str(),
                   std::strerror(errno));
    }
    int fd = -1;
    if (S_ISDIR(st.st_mode))
    {
        int flags = O_RDONLY;
#ifdef O_DIRECTORY
        flags |= O_DIRECTORY;
#endif
        fd = ::open(path.c_str(), flags);
    }
    else
    {
        fd = ::open(path.c_str(), O_RDWR);
        if (fd < 0 && (errno == EACCES || errno == EROFS))
        {
            fd = ::open(path.c_str(), O_RDONLY);
        }
    }
    if (fd < 0)
    {
        Rcpp::stop("fsync_path: cannot open '%s': %s", path.c_str(),
                   std::strerror(errno));
    }
    int rc = 0;
    do
    {
        rc = ::fsync(fd);
    } while (rc != 0 && errno == EINTR);
    int err = errno;
    ::close(fd);
    if (rc != 0)
    {
        Rcpp::stop("fsync_path: fsync failed for '%s': %s", path.c_str(),
                   std::strerror(err));
    }
#endif
}
