#ifndef MAINWINDOW_H
#define MAINWINDOW_H

#include <QMainWindow>
#include <vector>

QT_BEGIN_NAMESPACE
namespace Ui { class MainWindow; }
QT_END_NAMESPACE

class MainWindow : public QMainWindow
{
    Q_OBJECT

public:
    MainWindow(QWidget *parent = nullptr);
    ~MainWindow();

private slots:
    void onCalculateClicked();

private:
    Ui::MainWindow *ui;
    std::vector<std::vector<double>> iterations;

    // Mathematical functions
    double F1(const std::vector<double>& x);
    double F2(const std::vector<double>& x);
    std::vector<double> GradF(double (*F)(const std::vector<double>&), const std::vector<double>& x);
    double FindMin(double (*F)(const std::vector<double>&), const std::vector<double>& s, const std::vector<double>& p);
    std::vector<double> FletcherRievesMethod(int spaceSize, double (*F)(const std::vector<double>&));

    // Visualization
    void drawChart();
    void drawIsolines();
};

#endif // MAINWINDOW_H
